"""Pinned public inputs. Cache only under a caller-supplied directory outside Git."""

import hashlib
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory

FIRE = "https://s3-us-west-1.amazonaws.com/stergachis-manuscript-data/2024/Vollger_et_al/FIRE/GM12878"
BAM = FIRE + "/fire/GM12878.fire.bam"
GENOME = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit"
GIAB = (
    "https://giab.s3.amazonaws.com/release/NA12878_HG001/NISTv4.2.1/GRCh38/"
    "HG001_GRCh38_1_22_v4.2.1_benchmark"
)
HF = (
    "https://huggingface.co/kundajelab/smfnet-fiberseq-gm12878/resolve/"
    "c87faa400715c0b4f7d0fbab2d24e40bf0d1f7ba/"
)
DATA = {
    "fiber.json": (
        HF + "config.json",
        502,
        "b2e57c069a1c767b584490f902535f95f663d59fa0c79b71889767c1af446140",
    ),
    "fiber.safetensors": (
        HF + "model.safetensors",
        84768804,
        "c5f88d85be241d7c3165f0dcaa9536f0a0e3ef3feeeeb5558f34d9e164ae5ec8",
    ),
    "hg001.bed": (
        GIAB + ".bed",
        15479939,
        "dc3485e60447a3e863c34dfc063c3710ea5ed5efae50855c5197ba62538263b9",
    ),
    "hg001.vcf.gz": (
        GIAB + ".vcf.gz",
        125932193,
        "93bc4c2c696eaf13515ab058caecc064bfed704f85bac7482330ca91bc730daa",
    ),
    "hg001.vcf.gz.tbi": (
        GIAB + ".vcf.gz.tbi",
        1589208,
        "68a91b78042e66ed9a53ae4069ac7686abf02ea9a1f88da00e0054a7db06dccc",
    ),
    "peaks.bed.gz": (
        FIRE + "/FDR-peaks/FDR-FIRE-peaks.bed.gz",
        24512288,
        "fa2198851224532d788b72fb11b1a3755dfeea7258385ff31e3b3b738a7d655b",
    ),
    "fire.bai": (
        BAM + ".bai",
        82343712,
        "0bffc77ee6e087f5fda27cc36744a11fe39b55ca39bd06dea920d4be9e766f79",
    ),
}
RANGE_INFO = {
    BAM: (326249442731, "f41c084dd4e0700bfc57093c66cc4187-1245"),
    GENOME: (835393456, "31cb17b0-514f9499d2180"),
}
CURL = [
    "curl",
    "-q",
    "-fsSL",
    "--proto",
    "=https",
    "--retry",
    "3",
    "--connect-timeout",
    "15",
    "--max-time",
    "240",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cache_root(p):
    d = Path(p).resolve()
    repo = Path(__file__).resolve().parents[1]
    require(not d.is_relative_to(repo), "Store the data outside the project checkout")
    d.mkdir(parents=True, exist_ok=True, mode=0o700)
    return d


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(d, files):
    for file in files:
        uri, size, digest = DATA[file]
        path = d / file
        if not path.is_file():
            with TemporaryDirectory(dir=d) as stage:
                target = Path(stage) / "part"
                subprocess.run(
                    [*CURL, "--max-filesize", str(size), "-o", str(target), uri],
                    check=True,
                )
                require(sha(target) == digest, "Bad download: " + file)
                target.replace(path)
        require(
            path.stat().st_size == size and sha(path) == digest,
            "Unexpected input: " + file,
        )


def part(uri, start, n):
    """Fail closed on a missing range, different length or object revision."""
    total, tag = RANGE_INFO[uri]
    end = start + n - 1
    require(0 <= start <= end < total and n <= 8 * 2**20, "Invalid range")
    with TemporaryDirectory() as name:
        h = Path(name) / "headers"
        data = subprocess.run(
            [
                *CURL,
                "--max-filesize",
                str(n),
                "--range",
                f"{start}-{end}",
                "-D",
                str(h),
                uri,
            ],
            stdout=subprocess.PIPE,
            check=True,
        ).stdout
        lines = h.read_text().lower().splitlines()
        require(
            f"content-range: bytes {start}-{end}/{total}" in lines and len(data) == n,
            "Wrong byte range",
        )
        require(f'etag: "{tag}"' in lines, "Object has changed")
        return data


def local_write(path, data):
    with TemporaryDirectory(dir=path.parent) as name:
        f = Path(name) / "result"
        f.write_bytes(data)
        os.chmod(f, 0o600)
        f.replace(path)
