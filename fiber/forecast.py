"""A paired masked-read query using the released SMFNet CNN and GM12878 weights."""

import json
from pathlib import Path

import numpy as np
from sources import fetch, require, sha

CNN_SHA = "61b04afd86b162626be1bcb483a2881559887828a3d84d20a008589c88b97d96"
POS = np.arange(1024)
D = abs(POS - 512)
SIDE = ((POS + 32) // 64) % 2


def sequences(data):
    ref = str(data["sequence"])
    alt = ref[:1024] + str(data["alt"]) + ref[1025:]
    require(
        len(ref) == len(alt) == 2048 and ref != alt and set(ref + alt) <= set("ACGT"),
        "Expected a single substitution in 2048 DNA letters",
    )
    return ref, alt


def encode(calls, side):
    """The same measured context goes to each DNA version. Unknown=2."""
    return np.where((calls >= 0) & (SIDE != side), calls, 2).astype(np.int64)


def load_model(directory):
    import torch
    from safetensors.torch import load_file
    from smf_net import cnn

    require(sha(Path(cnn.__file__)) == CNN_SHA, "Use the pinned SMFNet implementation")
    torch.set_num_threads(1)
    fetch(directory, ["fiber.json", "fiber.safetensors"])
    cfg = json.loads((directory / "fiber.json").read_text())["cfg"]
    require(
        cfg["assay_type"] == "fiberseq_m6a" and cfg["input_length"] == 2048,
        "Wrong assay",
    )
    model = cnn.CNN(cnn.CNNConfig(**cfg["cnn_config"]))
    raw = load_file(directory / "fiber.safetensors", device="cpu")
    require(all(k.startswith("model.") for k in raw), "Unexpected checkpoint keys")
    model.load_state_dict({k[6:]: v for k, v in raw.items()}, strict=True)
    return model.eval()


def query(model, seqs, calls, batch_size=16, verify=False):
    """Return the all-masked profile and the held-block logits under each sequence.

    Uses the published CNN, precomputing DNA embeddings as in SMFNet.sample.
    These are one-pass logits, not reconstructed trajectories or generated reads.
    """
    import torch
    from torch.nn.functional import one_hot

    require(
        calls.ndim == 2 and calls.shape[1] == 1024 and np.isin(calls, [-1, 0, 1]).all(),
        "Invalid calls",
    )
    require((calls[:, 512] < 0).all(), "Never reveal the allele at the focal position")
    tokens = np.vstack((np.full(1024, 2), encode(calls, 0), encode(calls, 1)))
    out = []
    with torch.inference_mode():
        for seq in seqs:
            dna = torch.tensor([["ACGT".index(b) for b in seq]])
            one = one_hot(dna, 4).transpose(1, 2).float().contiguous()
            embed = model.dna_encoder(one)
            results = []
            for i in range(0, len(tokens), batch_size):
                tk = torch.from_numpy(tokens[i : i + batch_size])
                xx = one_hot(tk, 3).permute(0, 2, 1).float().contiguous()[None]
                logits = model(xx, dna_embed=embed)[0, :, 0]
                if verify and i == 0:
                    torch.testing.assert_close(
                        logits, model(xx, dna=one)[0, :, 0], rtol=5e-5, atol=5e-5
                    )
                results.append(logits.numpy())
            out.append(np.concatenate(results))
    y = np.stack(out).astype(np.float64)
    require(
        np.isfinite(y).all() and y.shape == (2, len(tokens), 1024),
        "Invalid model output",
    )
    a, b = np.split(y[:, 1:, :], 2, axis=1)
    return y[:, 0, :], np.where(SIDE == 0, a, b)
