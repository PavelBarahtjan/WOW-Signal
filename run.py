"""Rebuild the WOW! Signal results from the included numerical inputs."""

import argparse
import hashlib
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def verify():
    listed = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = ROOT / name
        if name in listed or not path.resolve().is_relative_to(ROOT):
            raise ValueError(f"Invalid file entry: {name}")
        listed.add(name)
        with path.open("rb") as f:
            observed = hashlib.file_digest(f, "sha256").hexdigest()
        if expected != observed:
            raise ValueError(f"SHA256 mismatch: {name}")
    if "run.py" not in listed or "original_data/event.tsv" not in listed:
        raise ValueError("Incomplete file list")
    print("Verified", len(listed), "files against SHA256SUMS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Check the file digests and exit. No packages needed.",
    )
    parser.add_argument(
        "--figures", action="store_true", help="Draw all figures under build/figures"
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="Include the longer sensitivity and signal recovery tests",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify inputs and compare the tables with results/",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python without -O. The analysis includes assertions.")
    if sys.version_info < (3, 11):
        parser.error("Python 3.11 or later required. Tested with 3.12.")
    if args.verify and (args.figures or args.full or args.check):
        parser.error(
            "--verify only checks file digests. Use --check to also calculate results."
        )
    if args.verify or args.check:
        verify()
    if args.verify:
        return
    for var in (
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OMP_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[var] = "1"
    os.environ["MPLBACKEND"] = "Agg"
    sys.dont_write_bytecode = True
    from analysis import (
        coordinates,
        calibration,
        motion,
        event,
        returns,
        green_bank,
        green_bank_search,
        stars,
        geometry,
        physics,
        receiver,
        passband,
        background,
        calibrator,
        seasons,
        checks,
    )

    workers = [
        coordinates,
        calibration,
        motion,
        event,
        returns,
        green_bank_search,
        green_bank,
        stars,
        geometry,
        physics,
        receiver,
        passband,
        background,
        calibrator,
        seasons,
    ]
    if args.full:
        from analysis import offsets, conditional

        workers.extend([offsets, conditional])
    for module in workers:
        print("Running", module.__name__, flush=True)
        if module in (event, receiver, passband, green_bank_search):
            module.main(full=args.full)
        else:
            module.main()
    checks.summary()
    if args.full:
        checks.long_tests()
    if args.check:
        checks.compare()
    if args.figures:
        from analysis import charts

        charts.main()
    print("Results written to build/")


if __name__ == "__main__":
    main()
