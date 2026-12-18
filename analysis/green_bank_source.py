"""Read selected Green Bank data from local HDF5 files or the Berkeley archive.

Fine files use hashed byte ranges. Medium files use the full HDF5 file.
Bitshuffle and LZ4 are decoded directly to avoid installing HDF5 plug-ins.
"""

import argparse
from functools import lru_cache
import hashlib
from pathlib import Path
import struct
from urllib.parse import urlsplit
import time

import numpy as np
import lz4.block

from .tables import ORIGINAL, OUT, read

cache = OUT / "green_bank"
manifest = read("green_bank_blocks", ORIGINAL)
keys = [k for k in manifest[0] if k.endswith(("_receiver", "_bary"))]


def digest(block, reference):
    if hashlib.sha256(block).hexdigest() != reference:
        raise ValueError("Source checksum failed. Check the URL and file version.")
    return block


def request(row, first, count, sha, directory, destination, partial):
    if destination.is_file():
        return digest(destination.read_bytes(), sha)
    url = row["url"]
    if not url.startswith("https://bldata.berkeley.edu/6EQUJ5/6EQUJ5_GBT/"):
        raise ValueError(url)
    if directory is not None:
        with (directory / Path(urlsplit(url).path).name).open("rb") as f:
            f.seek(first)
            return digest(f.read(count), sha)
    import requests

    last = first + count - 1
    headers = {"Accept-Encoding": "identity"}
    if partial:
        headers["Range"] = f"bytes={first}-{last}"
    for attempt in range(3):
        try:
            with requests.get(
                url, headers=headers, stream=True, timeout=(12, 90)
            ) as response:
                if response.status_code in (403, 429):
                    raise RuntimeError(
                        "Server refused the request. Stop and check archive access."
                    )
                response.raise_for_status()
                if partial and (
                    response.status_code != 206
                    or response.headers.get("Content-Range")
                    != f"bytes {first}-{last}/{row['file_bytes']}"
                ):
                    raise ValueError(
                        "The archive did not return the requested byte range"
                    )
                if int(response.headers.get("Content-Length", count)) != count:
                    raise ValueError("Unexpected size of archive response")
                raw = digest(response.content, sha)
                destination.write_bytes(raw)
                return raw
        except requests.RequestException:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def decode(raw, n):
    """Split a little endian float32 chunk into blocks of at most 2,048 samples."""
    size, block = struct.unpack_from(">QI", raw)
    if size != n * 4 or block != 8192:
        raise ValueError((size, block, n))
    offsets = {}
    pos = 12
    for start in range(0, size, block):
        count = struct.unpack_from(">I", raw, pos)[0]
        pos += 4
        offsets[start // 4] = (pos, count, min(size - start, block))
        pos += count
    assert pos == len(raw)

    @lru_cache(None)
    def unpack(j):
        a, count, sz = offsets[j]
        encoded = lz4.block.decompress(raw[a : a + count], uncompressed_size=sz)
        bits = np.unpackbits(
            np.frombuffer(encoded, dtype=np.uint8), bitorder="little"
        ).reshape(32, sz // 4)
        x = np.packbits(bits.T, axis=1, bitorder="little")
        return np.ascontiguousarray(x).view("<f4").ravel()

    return unpack


def fine(row, directory):
    scan = int(row["scan"])
    items = [q for q in manifest if int(q["scan"]) == scan]
    assert [int(q["sample"]) for q in items] == list(range(16))
    arrays = {k: np.empty((16, 24576), dtype="<f4") for k in keys}
    for t, q in enumerate(items):
        raw = request(
            row,
            int(q["byte_offset"]),
            int(q["byte_count"]),
            q["sha256"],
            directory,
            cache / f"chunk{scan}_{t}.bin",
            True,
        )
        unpack = decode(raw, 1048576)
        for key in keys:
            start = int(q[key]) - int(q["chunk0"])
            arrays[key][t] = np.concatenate(
                [unpack(j) for j in range(start, start + 24576, 2048)]
            )
    result = arrays["1419.9856_receiver"]
    digest(result.tobytes(), row["selected_f32_sha256"])
    np.savez_compressed(cache / f"fine{scan}.npz", **arrays)
    return result


def medium(row, directory):
    import io
    import h5py

    raw = request(
        row,
        0,
        int(row["file_bytes"]),
        row["file_sha256"],
        directory,
        cache / f"medium{row['scan']}.h5",
        False,
    )
    with h5py.File(io.BytesIO(raw), "r") as hf:
        d = hf["data"]
        assert d.chunks == (1, 1, 1024) and d.shape == (279, 1, 65536)
        for key in ("tstart", "tsamp", "fch1", "foff", "src_raj", "src_dej"):
            assert float(row[key]) == d.attrs[key]
        samples = []
        for t in range(279):
            mask, chunk = d.id.read_direct_chunk((t, 0, int(row["channel0"])))
            assert mask == 0
            samples.append(decode(chunk, 1024)(0))
    result = np.asarray(samples, dtype="<f4")
    digest(result.tobytes(), row["selected_f32_sha256"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--download", action="store_true", help="Use Berkeley files with a local cache"
    )
    source.add_argument(
        "--directory", type=Path, help="Directory containing the original HDF5 files"
    )
    parser.add_argument("--scan", choices=range(16, 28), type=int)
    parser.add_argument("--product", choices=["fine", "medium"])
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep the input checks enabled")
    cache.mkdir(exist_ok=True, parents=True)
    for product, extract in [("fine", fine), ("medium", medium)]:
        if args.product and args.product != product:
            continue
        with np.load(ORIGINAL / f"gbt_{product}.npz") as shipped:
            sample = shipped["power"]
        for row in read("green_bank", ORIGINAL):
            scan = int(row["scan"])
            if row["product"] != product or args.scan and args.scan != scan:
                continue
            power = extract(row, args.directory)
            np.testing.assert_array_equal(power, sample[scan - 16])
            print(product, scan, power.size, "values verified", flush=True)


if __name__ == "__main__":
    main()
