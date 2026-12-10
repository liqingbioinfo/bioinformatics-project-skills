#!/usr/bin/env bash
# Create the Python environment for the QTL tutorial with pyenv + venv.
#   bash setup_env.sh [python_version]        default 3.13.18 (the tested version)
# Result: .venv/ in this folder (git-ignored) and .python-version (commit it). Packages: the exact tested
# set in requirements.lock (installed with --no-deps), plus torch.
# Activate later with:  source .venv/bin/activate
#
# On an HPC login node without pyenv, install it in your home first (no admin rights needed):
#   curl -fsSL https://pyenv.run | bash          # then add the 3 lines it prints to ~/.bashrc
# Building Python needs a compiler and dev headers; on clusters load them first, e.g.
#   module load GCC   (names differ per cluster; ask your HPC docs). Or skip pyenv and use a
#   cluster Python module of the same version:  PYTHON_BIN=$(which python3.13) bash setup_env.sh
# plink2 (to convert genotypes) is not a Python package: use `module load plink2` or a static binary.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PYVER="${1:-3.13.18}"

if [[ -n "${PYTHON_BIN:-}" ]]; then
  py="$PYTHON_BIN"
elif command -v pyenv >/dev/null 2>&1; then
  pyenv install --skip-existing "$PYVER"
  pyenv local "$PYVER"                        # writes .python-version
  py="$(pyenv which python)"
else
  echo "pyenv not found and PYTHON_BIN not set. Install pyenv (see the header) or set PYTHON_BIN." >&2
  exit 1
fi
echo "Using $("$py" --version) at $py"
"$py" -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
if [[ "${TORCH_CUDA:-}" == "" ]]; then
  pip install "torch==2.15.0" --index-url https://download.pytorch.org/whl/cpu
else
  pip install "torch==2.15.0"                 # default wheel (CUDA); set TORCH_CUDA=1 on GPU nodes
fi
pip install --no-deps -r requirements.lock   # exact tested versions; see the note at its top
python - <<'PY'
import tensorqtl, torch, yaml, pgenlib, pyarrow
print("OK: tensorqtl", tensorqtl.__version__ if hasattr(tensorqtl, "__version__") else "", "| torch", torch.__version__,
      "| CUDA available:", torch.cuda.is_available())
PY
echo "Environment ready. Next:  source .venv/bin/activate && bash tests/run_test.sh"
