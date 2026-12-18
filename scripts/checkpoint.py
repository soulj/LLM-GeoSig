#!/usr/bin/env python
"""
Checkpoint directory outside work/ so a killed cell-line run resumes where it stopped.

Files are written tmp-then-rename so a half-written file is never taken as finished.
"""
import json
import os
from pathlib import Path


def _atomic_write(path: Path, write_fn):
    """Write via `write_fn(tmp_path)` then rename into place."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".partial")
    write_fn(tmp)
    os.replace(tmp, path)


class Checkpoint:
    """Incremental output dir. A falsy `root` disables checkpointing entirely."""

    def __init__(self, root, out_dir):
        self.root = Path(root) if root else None
        self.out_dir = Path(out_dir)
        if self.root:
            self.root.mkdir(parents=True, exist_ok=True)

    def has(self, name: str) -> bool:
        return bool(self.root) and (self.root / name).exists()

    def restore(self, name: str) -> bool:
        """Copy an already-checkpointed file into the task output dir."""
        if not self.has(name):
            return False
        self.out_dir.mkdir(parents=True, exist_ok=True)
        (self.out_dir / name).write_bytes((self.root / name).read_bytes())
        return True

    def emit_df(self, df, name: str, **to_csv_kwargs):
        """Write a dataframe to the output dir and mirror it into the checkpoint."""
        self.out_dir.mkdir(parents=True, exist_ok=True)
        df.to_csv(self.out_dir / name, **to_csv_kwargs)
        if self.root:
            _atomic_write(self.root / name,
                          lambda tmp: df.to_csv(tmp, **to_csv_kwargs))

    def emit_json(self, obj, name: str):
        self.out_dir.mkdir(parents=True, exist_ok=True)
        with open(self.out_dir / name, "w", encoding="utf-8") as fh:
            json.dump(obj, fh, indent=2)
        if self.root:
            def _w(tmp):
                with open(tmp, "w", encoding="utf-8") as fh:
                    json.dump(obj, fh, indent=2)
            _atomic_write(self.root / name, _w)

    def read_json(self, name: str, default=None):
        if not self.has(name):
            return default
        try:
            with open(self.root / name, encoding="utf-8") as fh:
                return json.load(fh)
        except (json.JSONDecodeError, OSError):
            return default

    def write_json(self, obj, name: str):
        if not self.root:
            return
        def _w(tmp):
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump(obj, fh, indent=2)
        _atomic_write(self.root / name, _w)

    def read_jsonl(self, name: str):
        """Records from an append log, tolerating a truncated final line."""
        rows = []
        if not self.has(name):
            return rows
        with open(self.root / name, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rows.append(json.loads(line))
                except json.JSONDecodeError:
                    break       # killed mid-append; drop the partial tail
        return rows

    def append_jsonl(self, record, name: str):
        """Append one record and fsync, so it survives an immediate kill."""
        if not self.root:
            return
        with open(self.root / name, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(record) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
