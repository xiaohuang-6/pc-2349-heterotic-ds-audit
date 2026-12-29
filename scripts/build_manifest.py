#!/usr/bin/env python3
"""Build or verify deterministic SHA-256 manifest (pc-manifest/1)."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

if sys.flags.optimize:
    raise SystemExit("ERROR: Python optimization (-O/-OO/PYTHONOPTIMIZE) is refused.")

EXCLUDE_DIRS = {".git", "__pycache__", ".pytest_cache"}
EXCLUDE_FILES = {"manifest.json", ".DS_Store"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files(root: Path) -> dict[str, str]:
    files: dict[str, str] = {}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        rel_dir = Path(dirpath).relative_to(root)
        for fn in sorted(filenames):
            if fn in EXCLUDE_FILES or fn.endswith((".pyc", ".pyo", ".tmp")):
                continue
            full = Path(dirpath) / fn
            rel = (rel_dir / fn).as_posix() if rel_dir != Path(".") else fn
            if rel == "scripts/crosscheck":
                continue
            files[rel] = sha256_file(full)
    return dict(sorted(files.items()))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--root", default=".")
    ap.add_argument("--manifest", default="manifest.json")
    args = ap.parse_args()

    root = Path(args.root).resolve()
    mpath = root / args.manifest
    actual = collect_files(root)

    if args.verify:
        data = json.loads(mpath.read_text(encoding="utf-8"))
        if data.get("schema") != "pc-manifest/1":
            print("ERROR: bad manifest schema", file=sys.stderr)
            return 1
        expected = data.get("files", {})
        if actual != expected:
            missing = sorted(set(expected) - set(actual))
            extra = sorted(set(actual) - set(expected))
            changed = sorted(k for k in set(expected) & set(actual) if expected[k] != actual[k])
            print(f"ERROR: manifest mismatch missing={missing} extra={extra} changed={changed}", file=sys.stderr)
            return 1
        print(f"MANIFEST_OK: {len(expected)} files verified")
        return 0

    payload = {
        "schema": "pc-manifest/1",
        "problem": "PC-2349",
        "hash_algorithm": "sha256",
        "file_count": len(actual),
        "files": actual,
    }
    mpath.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"MANIFEST_WRITTEN: {len(actual)} files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
