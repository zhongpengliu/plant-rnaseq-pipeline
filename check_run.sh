#!/usr/bin/env bash
# 只读核验最近一次 Snakemake 日志与核心结果。深入检查请另用 check_quality.sh。
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
find_pixi
exec bash "$SCRIPT_DIR/scripts/pixi_run.sh" "$PIXI" "$PIXI_MANIFEST" workflow \
    python "$SCRIPT_DIR/scripts/check_results.py" run "$@"
