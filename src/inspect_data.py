"""Inventory data and verify original archive checksums."""
import argparse
import hashlib
from pathlib import Path

EXPECTED = {"R1.7z": "62498276b6fa90dd91cb2b7cc7688d3e",
            "Structure.zip": "6f20340e9a3ba2072dbe2d36af1d6e40"}

def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="+", type=Path)
    args = parser.parse_args()
    for path in args.paths:
        if path.is_dir():
            files = sorted(path.rglob("ST_*.dat"))
            print(f"{path}: {len(files)} time-series files")
            for p in files[:8]:
                print(p, p.stat().st_size)
            if not files:
                raise SystemExit("No recordings found")
            with files[0].open("rb") as f:
                print("First 400 bytes:", repr(f.read(400)))
        elif path.is_file():
            observed = digest(path, "md5")
            print(path, "md5", observed)
            if path.name in EXPECTED and observed != EXPECTED[path.name]:
                raise SystemExit("Archive checksum mismatch")
        else:
            raise SystemExit(f"Missing: {path}")

if __name__ == "__main__":
    main()
