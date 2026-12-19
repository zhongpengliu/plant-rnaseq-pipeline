#!/usr/bin/env bash
# 读取运行选项并启动 Snakemake；WGCNA 局部入口要求已有 counts 或网络/TOM。
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
# Publication-pathway mode is offline: it does not start Snakemake, Pathview or pixi,
# and it never writes into results/pathways/.
for arg in "$@"; do
    if [[ $arg == --pathway-pub-only ]]; then
        exec bash "$SCRIPT_DIR/scripts/pathway_pub/run_pathway_pub.sh" "$@"
    fi
done
# 软件环境由 pixi 管理（见 pixi.toml）；先用 install_envs.sh 创建，check_envs.sh 检查。
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
find_pixi
export PIXI_BIN="$PIXI"
exec bash "$SCRIPT_DIR/scripts/pixi_run.sh" "$PIXI" "$PIXI_MANIFEST" workflow python "$SCRIPT_DIR/scripts/launch.py" "$@"
