"""Resolve historical resource names within an unpacked companion."""
import csv
from functools import lru_cache
from hashlib import file_digest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CROSSWALK = ROOT / "provenance" / "RESOURCE_PATHS.tsv"


def contained_path(name):
    path = Path(name)
    if path.is_absolute():
        path = path.relative_to(ROOT)
    if not path.parts or ".." in path.parts:
        raise ValueError(f"Invalid companion resource path: {name}")
    result = ROOT / path
    if any(p.is_symlink() for p in (result, *result.parents) if p.is_relative_to(ROOT)):
        raise ValueError(f"Symbolic link in companion resource path: {name}")
    return result


@lru_cache
def path_index():
    entries = {}
    targets = set()
    with contained_path(CROSSWALK).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            old = row["historical_path"]
            target = row["runtime_path"]
            if old in entries or target in targets:
                raise ValueError(f"Ambiguous historical resource mapping: {old} -> {target}")
            contained_path(old)
            contained_path(target)
            entries[old] = row
            targets.add(target)
    return entries


def resource_path(name):
    """Resolve a required file and verify pinned compatibility inputs."""
    logical = contained_path(name).relative_to(ROOT).as_posix()
    entry = path_index().get(logical)
    physical = contained_path(entry["runtime_path"] if entry else logical)
    if not physical.is_file():
        raise FileNotFoundError(f"Missing companion resource {logical} at {physical.relative_to(ROOT)}")
    if entry and entry["runtime_sha256"]:
        with physical.open("rb") as stream:
            actual = file_digest(stream, "sha256").hexdigest()
        if actual != entry["runtime_sha256"]:
            raise ValueError(f"Historical resource SHA-256 mismatch: {logical}")
    return physical


def resource_directory(name, member):
    """Resolve the directory of a known member without guessing directory aliases."""
    logical = Path(name) / member
    physical = resource_path(logical)
    suffix = Path(member).parts
    if physical.parts[-len(suffix):] != suffix:
        raise ValueError(f"Historical directory member has changed layout: {logical}")
    return physical.parents[len(suffix) - 1]
