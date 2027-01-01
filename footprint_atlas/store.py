"""Portable, deterministic outputs. The manifest is written last."""

from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import tempfile

FORMAT = "footprint-atlas/1"


def encode(obj):
    return json.dumps(
        obj, ensure_ascii=False, separators=(",", ":"), sort_keys=True, allow_nan=False
    )


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def contents(base):
    files = {}
    for path in sorted(base.rglob("*")):
        if path.is_symlink():
            raise ValueError("Results cannot contain symlinks")
        key = path.relative_to(base).as_posix()
        if path.is_file() and key != "manifest.json":
            files[key] = digest(path)
    return files


def verify(base):
    manifest = base / "manifest.json"
    if base.is_symlink() or manifest.is_symlink() or not manifest.is_file():
        raise ValueError(
            "Missing manifest or unsafe link. Use a completed output directory"
        )
    doc = json.loads(manifest.read_text(encoding="utf-8"))
    if not isinstance(doc, dict) or doc.get("format") != FORMAT:
        raise ValueError("Unknown result format")
    entries = doc.get("files")
    if (
        not isinstance(entries, dict)
        or not set(entries).intersection(
            {
                "report.json.gz",
                "plan.json",
                "association.json.gz",
                "within.json.gz",
                "triples.json.gz",
                "labels.json.gz",
                "combinations.json.gz",
                "letters.json.gz",
                "compact.json.gz",
                "budget.json",
                "coupling.json.gz",
            }
        )
        or not all(
            isinstance(k, str) and isinstance(v, str) and len(v) == 64
            for k, v in entries.items()
        )
    ):
        raise ValueError("Incomplete result manifest")
    actual = contents(base)
    if actual != doc["files"]:
        bad = [
            k
            for k in sorted(set(actual) | set(doc["files"]))
            if actual.get(k) != doc["files"].get(k)
        ]
        raise ValueError(
            "Result files changed, missing or unexpected: " + ", ".join(bad[:5])
        )
    return doc


@contextmanager
def transaction(out):
    if out.exists() or out.is_symlink():
        raise FileExistsError(
            "Choose a new output directory. Existing files are protected."
        )
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".atlas-") as name:
        stage = Path(name)
        yield stage
        manifest = dict(format=FORMAT, files=contents(stage))
        out.mkdir(mode=0o700)
        for child in stage.iterdir():
            child.rename(out / child.name)
        (out / "manifest.json").write_text(encode(manifest) + "\n", encoding="utf-8")


@contextmanager
def text_output(path):
    if path.suffix == ".gz":
        with (
            path.open("xb") as raw,
            gzip.GzipFile(
                filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=2
            ) as binary,
            io.TextIOWrapper(binary, encoding="utf-8", newline="") as stream,
        ):
            yield stream
    else:
        with path.open("x", encoding="utf-8", newline="") as stream:
            yield stream


@contextmanager
def csv_table(path, keys):
    with text_output(path) as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        yield writer


def save_rows(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with csv_table(path, keys) as f:
        f.writerows(rows)


def read_report(base):
    with gzip.open(base / "report.json.gz", "rt", encoding="utf-8") as f:
        data = json.load(f)
    if data.get("format") != FORMAT:
        raise ValueError("Unknown report format")
    return data
