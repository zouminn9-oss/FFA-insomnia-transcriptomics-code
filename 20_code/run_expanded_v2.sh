#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONHASHSEED=20260928 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
python_bin="${FFA_INSOMNIA_PYTHON:-python3}"
"$python_bin" "$script_dir/32_expand_perturbations.py"
"$python_bin" "$script_dir/32b_expanded_compound_alignment.py"
"$python_bin" "$script_dir/33_expanded_perturbation_figures.py"
