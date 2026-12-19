#!/usr/bin/env bash
# 使用项目锁定的 r 环境，计算时不安装包。
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
find_pixi
exec bash "$SCRIPT_DIR/scripts/pixi_run.sh" "$PIXI" "$PIXI_MANIFEST" r \
    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        Rscript "$SCRIPT_DIR/scripts/run_gsea_gsva.R" "$@"
