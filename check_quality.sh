#!/usr/bin/env bash
# 独立检查已完成的项目，结果写入项目的 results/quality/。
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
find_pixi
exec bash "$SCRIPT_DIR/scripts/pixi_run.sh" "$PIXI" "$PIXI_MANIFEST" workflow \
    python "$SCRIPT_DIR/scripts/check_results.py" quality "$@"
