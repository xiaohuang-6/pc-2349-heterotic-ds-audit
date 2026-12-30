#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python execution modes (must keep all runtime assertions active)
case ":${PYTHONOPTIMIZE:-}:" in
  *::) ;;
  *) echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is refused." >&2; exit 2 ;;
esac
for arg in "$@"; do
  if [[ "$arg" == "-O" || "$arg" == "-OO" ]]; then
    echo "ERROR: Python optimization flag $arg is refused." >&2
    exit 2
  fi
done

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

PYTHON="${PYTHON:-python3}"

# Ensure clean bytecode state before running
rm -rf scripts/__pycache__

echo "=== [1/7] Theorem 1: D-dimensional perturbative dilaton obstruction ==="
"$PYTHON" -B scripts/prove_theorem_1.py --out data/results_t1.json

echo "=== [2/7] Theorem 2: Log-concave uplift no-go & arXiv:2506.04059v2 audit ==="
"$PYTHON" -B scripts/prove_theorem_2.py --out data/results_t2.json

echo "=== [3/7] Theorem 3: Heterotic modular-invariant no-go & Kähler loophole ==="
"$PYTHON" -B scripts/prove_theorem_3.py --out data/results_t3.json

echo "=== [4/7] Theorem 4: One-loop modular integrals, 1608.04582 & 2407.19980 ==="
"$PYTHON" -B scripts/prove_theorem_4.py --out data/results_t4.json

echo "=== [5/7] Theorem 5: Banks-Zaks two-loop stabilization & exact Bessel 3-loop dS no-go ==="
"$PYTHON" -B scripts/prove_theorem_5.py --out data/results_t5.json

echo "=== [6/7] Dynamic primary-source audit & ISO C++17 cross-check ==="
"$PYTHON" -B scripts/audit_literature.py --out data/audit_report.json
g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp -o /tmp/pc2349_crosscheck_$$
/tmp/pc2349_crosscheck_$$ data/crosscheck_results.json
rm -f /tmp/pc2349_crosscheck_$$

echo "=== [7/7] Full integrity, manifest & 39-test adversarial tamper suite ==="
"$PYTHON" -B scripts/check_all.py

PYC_COUNT="$(find "$ROOT" -maxdepth 4 \( -name '*.pyc' -o -name '*.pyo' -o -name '__pycache__' \) | wc -l)"
echo "PYC_COUNT=$PYC_COUNT"
if [[ "$PYC_COUNT" -ne 0 ]]; then
  echo "ERROR: Bytecode artifacts found!" >&2
  exit 3
fi
echo "VERIFY_OK"
