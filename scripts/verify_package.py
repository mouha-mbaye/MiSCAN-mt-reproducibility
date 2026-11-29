#!/usr/bin/env python3
"""Verify the shipped file inventory, byte counts and SHA-256 digests."""
import csv
from hashlib import sha256
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]


def verify():
    listed = set()
    with (ROOT / "MANIFEST.tsv").open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["path"]
            path = PurePosixPath(name)
            if path.is_absolute() or ".." in path.parts or name in listed:
                raise ValueError(f"Invalid manifest path: {name}")
            listed.add(name)
            p = ROOT / path
            if any(x.is_symlink() for x in (p, *p.parents) if x.is_relative_to(ROOT)):
                raise ValueError(f"Unexpected symbolic link: {name}")
            if p.stat().st_size != int(row["bytes"]):
                raise ValueError(f"Size mismatch: {name}")
            with p.open("rb") as data:
                digest = sha256()
                for block in iter(lambda: data.read(1024 * 1024), b""):
                    digest.update(block)
                if digest.hexdigest() != row["sha256"]:
                    raise ValueError(f"SHA-256 mismatch: {name}")
    for name in ("MANIFEST.tsv", "CHECKSUMS.sha256"):
        if not (ROOT/name).is_file():
            raise ValueError(f"Missing package control file: {name}")
    print(f"{len(listed)} payload files verified")


if __name__ == "__main__":
    verify()
