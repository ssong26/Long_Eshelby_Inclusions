#!/bin/sh
# Numerical checks; not part of the proofs. Under one minute.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
python3 checks/check_formulas.py > outputs/check_formulas.txt || { cat outputs/check_formulas.txt; exit 1; }
python3 checks/check_J.py --full > outputs/check_J.txt || { cat outputs/check_J.txt; exit 1; }
tail -n 1 outputs/check_formulas.txt outputs/check_J.txt
