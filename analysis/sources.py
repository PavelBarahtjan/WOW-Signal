"""Optional primary source downloads. The scientific run uses no network."""

import argparse
import hashlib
from pathlib import Path
import time
from urllib.parse import urlsplit
from urllib.request import urlopen, Request

from .tables import ORIGINAL, OUT, read

CACHE = OUT / "sources"
HOSTS = {
    "raw.githubusercontent.com",
    "ohiomemory.org",
    "naapo.org",
    "alasky.cds.unistra.fr",
    "lambda.gsfc.nasa.gov",
}


def verify(path, digest):
    with path.open("rb") as f:
        actual = hashlib.file_digest(f, "sha256").hexdigest()
    if actual != digest:
        raise ValueError(f"Source changed or incomplete: {path.name}, SHA256 {actual}")


def source(entry):
    name = entry["file"]
    if Path(name).name != name or name in ("", ".", ".."):
        raise ValueError(name)
    return CACHE / name


def files(group):
    return [q for q in read("sources", ORIGINAL) if q["group"] == group]


def download(entry):
    url = entry["url"]
    if (
        urlsplit(url).scheme not in ("http", "https")
        or urlsplit(url).hostname not in HOSTS
    ):
        raise ValueError(url)
    dest = source(entry)
    if dest.exists():
        verify(dest, entry["sha256"])
        return
    CACHE.mkdir(exist_ok=True, parents=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(3):
        try:
            request = Request(
                url, headers={"User-Agent": "WOW-Signal/1.0 research data verification"}
            )
            with urlopen(request, timeout=90) as response, tmp.open("wb") as f:
                while block := response.read(1024 * 1024):
                    f.write(block)
            verify(tmp, entry["sha256"])
            tmp.replace(dest)
            return
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "group",
        choices=sorted(
            {q["group"] for q in read("sources", ORIGINAL) if q["group"] != "reference"}
        ),
    )
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--file", help="Check just one file in the group")
    args = parser.parse_args()
    entries = files(args.group)
    if args.file:
        entries = [q for q in entries if q["file"] == args.file]
    if not entries:
        parser.error("No such file in this source group")
    for i, q in enumerate(entries, 1):
        if args.verify_only:
            verify(source(q), q["sha256"])
        else:
            download(q)
        print(i, len(entries), q["file"], "verified", flush=True)


if __name__ == "__main__":
    main()
