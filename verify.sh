#!/usr/bin/env bash
set -euo pipefail

# Refuse Python optimization flags upfront with literal exit 2
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "Refusing to run under PYTHONOPTIMIZE=${PYTHONOPTIMIZE}" >&2
  exit 2
fi
export PYTHONDONTWRITEBYTECODE=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

echo "[1/7] Running SymPy + 80-dps Arb/mpmath proofs..."
python3 scripts/prove_theorem_1.py
python3 scripts/prove_theorem_2.py
python3 scripts/prove_theorem_3.py
python3 scripts/prove_theorem_4.py
python3 scripts/audit_literature.py

echo "[2/7] Compiling and running zero-warning ISO C++17 cross-check..."
TMPBIN="$(mktemp -d)"
trap 'rm -rf "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o "$TMPBIN/crosscheck"
"$TMPBIN/crosscheck" data

echo "[3/7] Verifying manifest.json SHA-256 checksums..."
python3 - <<'PY'
import hashlib, json, os, sys
if not __debug__:
    sys.exit(2)
man = json.load(open("manifest.json"))
files = man["files"]
for rel, exp in sorted(files.items()):
    assert os.path.isfile(rel), f"missing {rel}"
    got = hashlib.sha256(open(rel, "rb").read()).hexdigest()
    assert got == exp, f"sha256 mismatch on {rel}: {got} != {exp}"
print(f"MANIFEST_OK={len(files)}")
PY

echo "[4/7] Running adversarial tamper suite + -O/PYTHONOPTIMIZE=1 refusal..."
python3 tests/test_tamper.py

echo "[5/7] Checking PYC_COUNT=0 and no redistributed PDFs/.tex..."
PYC_COUNT=$(python3 -c '
import os
n = 0
for d, dirs, files in os.walk("."):
    if ".git" in d.split(os.sep): continue
    for f in files:
        if f.endswith((".pyc", ".pyo")): n += 1
print(n)
')
echo "PYC_COUNT=${PYC_COUNT}"
[[ "$PYC_COUNT" -eq 0 ]]

PDF_TEX_COUNT=$(python3 -c '
import os
n = 0
for d, dirs, files in os.walk("."):
    if ".git" in d.split(os.sep): continue
    for f in files:
        if f.endswith((".pdf", ".tex")): n += 1
print(n)
')
echo "PDF_TEX_COUNT=${PDF_TEX_COUNT}"
[[ "$PDF_TEX_COUNT" -eq 0 ]]

echo "[6/7] Checking LEAK_HITS=0..."
LEAK_HITS=$(python3 - <<'PY'
import os, re
pats = [re.compile(p) for p in [
    r"/global/" + r"homes/", r"/pscr" + r"atch/", r"gh" + r"p_[A-Za-z0-9]{20,}", r"github_" + r"pat_[A-Za-z0-9_]{20,}",
    r"AI" + r"za[A-Za-z0-9_-]{20,}", r"s" + r"k-[A-Za-z0-9]{20,}", r"BEGIN (RSA|OPENSSH|EC) " + r"PRIVATE KEY",
    r"answer_" + r"keys/", r"xhu" + r"ang6",
]]
hits = 0
for d, dirs, files in os.walk("."):
    if ".git" in d.split(os.sep): continue
    for f in files:
        fp = os.path.join(d, f)
        try:
            txt = open(fp, "r", encoding="utf-8", errors="ignore").read()
        except Exception:
            continue
        for pat in pats:
            if pat.search(txt):
                print(f"LEAK in {fp}: {pat.pattern}")
                hits += 1
print(hits)
PY
)
echo "$LEAK_HITS"
TAIL_HITS=$(echo "$LEAK_HITS" | tail -n 1)
[[ "$TAIL_HITS" -eq 0 ]]

echo "[7/7] VERIFY_SH=PASS"
