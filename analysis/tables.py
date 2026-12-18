"""Simple, portable tabular inputs and deterministic output formatting."""

import csv
import math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
ORIGINAL = ROOT / "original_data"
OUT = ROOT / "build"


def read(name, folder=OUT):
    with (folder / f"{name}.tsv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def number(x, full=False):
    if isinstance(x, (float, np.floating)):
        if math.isnan(x):
            return ""
        if not math.isfinite(x):
            raise ValueError(f"Nonfinite output: {x}")
        if full:
            return repr(float(x))
        return format(x, ".11g")
    return x


def write(name, rows):
    rows = list(rows)
    if not rows:
        raise ValueError(f"No rows in {name}")
    OUT.mkdir(exist_ok=True)
    with (OUT / f"{name}.tsv").open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, delimiter="\t", fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        for row in rows:
            # Preserve the parameters used to start a second numerical fit.
            exact = (
                {"amplitude", "center_s", "width_s", "heading_deg"}
                if name in ("responses", "orbit_constructions")
                else set()
            )
            out.writerow({k: number(v, k in exact) for k, v in row.items()})
    return rows


def decode(chars):
    """A dot is blank. A printed 0 is a mark for the scan comparisons."""
    if len(chars) != 50:
        raise ValueError(f"Expected 50 channels, got {len(chars)}")
    return [0 if c == "." else max(1, int(c, 36)) for c in chars]
