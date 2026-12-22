#!/usr/bin/env bash
# Usable before Pixi is installed. Create a complete copy or initialize in place.
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
python=python3
if [[ -x "$ROOT/.pixi/envs/workflow/bin/python" ]]; then
    python="$ROOT/.pixi/envs/workflow/bin/python"
fi
exec "$python" -B "$ROOT/scripts/project.py" "$@"
