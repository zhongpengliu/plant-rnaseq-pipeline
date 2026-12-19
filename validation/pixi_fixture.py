"""Shared test fixtures. Copy source files only, never the checkout or user data."""
import os
from pathlib import Path
import shutil
import sys


ROOT = Path(__file__).resolve().parents[1]


def copy_source(dest):
    dest.mkdir()
    for name in ("VERSION", "Snakefile", "pixi.lock", "pixi.toml", "metadata.sh", "run.sh",
                 "install_envs.sh", "check_envs.sh", "check_run.sh", "new_project.sh"):
        shutil.copy2(ROOT / name, dest / name)
    for name in ("scripts", "rules", "resources"):
        shutil.copytree(ROOT / name, dest / name,
                        ignore=shutil.ignore_patterns("__pycache__", ".pixi", "*.pyc"))
    (dest / "config").mkdir()
    for source in (ROOT / "config").glob("*.example.*"):
        shutil.copy2(source, dest / "config" / source.name)


def real_r_env(base):
    """Activate real environments for a copied source, logging each R analysis call."""
    launcher = base / "launchers"
    launcher.mkdir()
    pixi = os.environ.get("PIXI_BIN") or shutil.which("pixi") or str(Path.home()/".pixi/bin/pixi")
    env = dict(os.environ, PIXI_BIN=str(launcher / "pixi"), REAL_PIXI=pixi,
               ORIGINAL_MANIFEST=str(ROOT / "pixi.toml"), R_CALL_LOG=str(base / "R_calls.jsonl"),
               TEST_BIN=str(launcher), TEST_PYTHON=sys.executable, XDG_CACHE_HOME=str(base / "cache"),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    (launcher / "pixi").write_text('''#!/usr/bin/env bash
set -euo pipefail
[[ $1 == shell-hook && $2 == --manifest-path && $4 == --environment ]]
"$REAL_PIXI" "$1" "$2" "$ORIGINAL_MANIFEST" "${@:4}"
if [[ $5 == r ]]; then
    echo 'export TEST_RSCRIPT="$(command -v Rscript)"'
    echo 'export PATH="$TEST_BIN:$PATH"'
fi
''')
    (launcher / "Rscript").write_text('''#!/usr/bin/env bash
set -euo pipefail
"$TEST_PYTHON" -c 'import json,os,sys
with open(os.environ["R_CALL_LOG"], "a") as log:
    print(json.dumps(sys.argv[1:]), file=log)' "$@"
exec "$TEST_RSCRIPT" "$@"
''')
    for path in launcher.iterdir():
        path.chmod(0o755)
    return env
