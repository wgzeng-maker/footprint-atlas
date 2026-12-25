import numpy as np

r = np.load("input.npz")


def dna(k):
    return ["".join("ACGT"[v] for v in x) for x in r[f"d{k}"]]


if __name__ == "__main__":
    words = set()
    for k in range(len(r.files) // 2):
        seq = dna(k)[0].replace("C", "T")
        words.update(seq[i : i + 24] for i in range(725, 1325))
    print(*sorted(words), sep="\n")
