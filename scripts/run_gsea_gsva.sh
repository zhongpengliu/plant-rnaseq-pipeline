#!/usr/bin/env bash
# 离线调用本模板的 GSEA/GSVA 脚本。使用官方 pixi r 环境（--as-is，不改 .pixi）
# 加上模板内隔离库 .r_libs_gsea_gsva。计算节点禁止在此安装软件。
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
LIB="$ROOT/.r_libs_gsea_gsva"
DEP="$ROOT/.deps_gsea_gsva/.pixi/envs/default"
PIXI_BIN="${PIXI_BIN:-${_pixi:-${PIXI:-}}}"
if [[ -z "${PIXI_BIN}" ]]; then
    PIXI_BIN="${HOME}/.pixi/bin/pixi"
fi
if [[ ! -x "$ROOT/.pixi/envs/r/bin/Rscript" ]]; then
    echo "找不到模板的 r 环境：$ROOT/.pixi/envs/r/bin/Rscript" >&2
    echo "请按 README 用 .pixi 软链接复用已安装环境，不要对共享环境运行 pixi install。" >&2
    exit 1
fi
if [[ ! -d "$LIB/GSVA" ]]; then
    echo "缺少 v23 隔离作图/富集库：$LIB/GSVA" >&2
    echo "请在登录节点（可联网）运行：bash scripts/install_gsea_gsva_env.sh" >&2
    echo "不要在计算节点安装，计算节点没有外网。" >&2
    exit 1
fi
export R_LIBS_USER="$LIB"
if [[ -d "$DEP" ]]; then
    export GSEA_GSVA_ZLIB="$DEP"
    export PATH="$DEP/bin:${PATH-}"
    export LD_LIBRARY_PATH="$DEP/lib:${LD_LIBRARY_PATH-}"
    export PKG_CONFIG_PATH="$DEP/lib/pkgconfig:${PKG_CONFIG_PATH-}"
fi
# 激活官方 r 环境以使用其中的 fgsea 等已有包与动态库，但不修改该环境。
exec bash "$ROOT/scripts/pixi_run.sh" "$PIXI_BIN" "$ROOT/pixi.toml" r \
    env R_LIBS_USER="$R_LIBS_USER" \
        GSEA_GSVA_ZLIB="${GSEA_GSVA_ZLIB-}" \
        PATH="$PATH" \
        LD_LIBRARY_PATH="${LD_LIBRARY_PATH-}" \
        "$ROOT/.pixi/envs/r/bin/Rscript" \
        "$ROOT/scripts/run_gsea_gsva.R" "$@"
