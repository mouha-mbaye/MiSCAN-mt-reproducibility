"""Publish validated stage records without replacing prior evidence."""
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile


def publish(path, data, validate=lambda _: None):
    path = Path(path)
    with NamedTemporaryFile(dir=path.parent, prefix="." + path.name + ".",
                            delete=False) as handle:
        temp = Path(handle.name)
        try:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
            validate(temp)
            os.link(temp, path)
        finally:
            temp.unlink()


def dump(path, data):
    publish(path, (json.dumps(data, indent=2, ensure_ascii=False) + "\n").encode(),
            lambda temp: json.loads(temp.read_text()))
