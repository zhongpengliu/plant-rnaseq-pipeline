#!/usr/bin/env bash
# 从信息表生成正式输入，或用 --discover 在确认分组前只生成配对草稿。
# FASTQ 后缀负责配对；condition 决定分组；compare_within 决定自动比较范围。
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
find_pixi
bash "$SCRIPT_DIR/scripts/pixi_run.sh" "$PIXI" "$PIXI_MANIFEST" workflow python "$SCRIPT_DIR/scripts/metadata.py" "$@"
