#!/usr/bin/env bash
# Create <template>/.venv_pathway_pub (matplotlib + numpy), typically on a login node.
# Uses the pixi *workflow* CPython only as a base interpreter.
# Does not write into any pixi environment prefix.
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd -- "$SCRIPT_DIR/../.." && pwd)
VENV="$ROOT/.venv_pathway_pub"
BASE_PYTHON="${PATHWAY_PUB_BASE_PYTHON:-$ROOT/.pixi/envs/workflow/bin/python}"

if [[ ! -x "$BASE_PYTHON" ]]; then
  echo "ERROR: base interpreter not found: $BASE_PYTHON" >&2
  exit 2
fi

# Refuse to install into the pixi prefix itself.
case "$VENV" in
  */.pixi/*)
    echo "ERROR: refusing to create the venv inside a pixi prefix: $VENV" >&2
    exit 2
    ;;
esac

echo "BASE_PYTHON=$BASE_PYTHON"
"$BASE_PYTHON" -c 'import sys; assert sys.version_info >= (3, 10), sys.version'
if [[ ! -x "$VENV/bin/python" ]]; then
  "$BASE_PYTHON" -m venv "$VENV"
fi
# ensure pip exists inside the venv only
if ! "$VENV/bin/python" -m pip --version >/dev/null 2>&1; then
  "$VENV/bin/python" -m ensurepip --upgrade
fi
"$VENV/bin/python" -m pip install --upgrade pip
"$VENV/bin/python" -m pip install 'matplotlib>=3.8' 'numpy>=1.26'
"$VENV/bin/python" - <<'PY'
import matplotlib, numpy, sys
print("python", sys.version.split()[0])
print("executable", sys.executable)
print("numpy", numpy.__version__)
print("matplotlib", matplotlib.__version__)
assert "venv_pathway_pub" in sys.executable
PY
echo "OK $VENV"
