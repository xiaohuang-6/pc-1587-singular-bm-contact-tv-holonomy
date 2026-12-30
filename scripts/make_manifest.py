#!/usr/bin/env python3
"""Regenerate deterministic manifest.json SHA-256 index (excludes .git and manifest.json)."""
import hashlib
import json
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under Python optimization (-O / PYTHONOPTIMIZE).\n")
    sys.exit(2)
sys.dont_write_bytecode = True

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
files = {}
for d, dirs, fnames in os.walk(REPO):
    dirs.sort()
    if ".git" in d.split(os.sep):
        continue
    for fn in sorted(fnames):
        if fn == "manifest.json" or fn.endswith((".pyc", ".pyo", ".pdf", ".tex")):
            continue
        fp = os.path.join(d, fn)
        rel = os.path.relpath(fp, REPO).replace(os.sep, "/")
        files[rel] = hashlib.sha256(open(fp, "rb").read()).hexdigest()

out = {"schema": "pc-manifest/1", "file_count": len(files), "files": files}
with open(os.path.join(REPO, "manifest.json"), "w") as fh:
    json.dump(out, fh, indent=2, sort_keys=True)
    fh.write("\n")
print(f"Wrote manifest.json with {len(files)} files.")
