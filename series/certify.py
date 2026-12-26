"""Evaluate small transport programs using stored witnesses or a fresh solve."""

from fractions import Fraction as F
from dataclasses import dataclass, field

from patches.tables import data, emit, require
from .grid import program


def pack(xs):
    return " ".join(f"{j}={x}" for j, x in enumerate(xs) if x)


def unpack(text, n):
    v = [F(0)] * n
    for item in text.split():
        j, x = item.split("=")
        v[int(j)] = F(x)
    require(pack(v) == text, "Noncanonical witness")
    return v


@dataclass
class Ledger:
    folder: object
    refit: bool = False
    write: bool = False
    results: dict = field(default_factory=dict, init=False)
    filename: str = "proofs.csv.gz"

    def __post_init__(self):
        require(not self.write or self.refit, "Writing requires a refit")
        self.saved = {}
        if not self.refit:
            for row in data(self.folder / self.filename):
                key = row["task"]
                require(key not in self.saved, "Duplicate task")
                self.saved[key] = row

    def value(self, name, points, target=None, error=None, upper=False):
        require(name not in self.results, "Repeated program")
        lp = program(points, target, error, upper)
        if self.refit:
            from .solve import solve

            x, y = solve(lp)
        else:
            row = self.saved.pop(name)
            x = unpack(row["mass"], len(lp.cost))
            y = unpack(row["bound"], len(lp.rows))
        val = lp.check(x, y)
        self.results[name] = dict(task=name, mass=pack(x), bound=pack(y))
        return -val if upper else val

    def forecast(self, key, points, target):
        error = self.value(key + "-fit", points)
        lo = self.value(key + "-min", points, target, error)
        hi = self.value(key + "-max", points, target, error, True)
        return error, (lo, hi)

    def finish(self):
        require(not self.saved, "Unused certificates")
        if self.write or not self.refit:
            emit(self.filename, self.results.values(), self.write, self.folder)
        else:
            print("Verified", len(self.results), "fresh exact optima")
