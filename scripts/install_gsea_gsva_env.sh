#!/usr/bin/env bash
# 仅在登录节点运行：为 v23 创建隔离的 zlib/ImageMagick 前缀与 R 包库。
# 不写入、不改动共享 .pixi（v11/v21/v22）。计算节点无外网，禁止在作业里调用本脚本。
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
LIB="$ROOT/.r_libs_gsea_gsva"
DEP="$ROOT/.deps_gsea_gsva"
PIXI_BIN="${PIXI_BIN:-${HOME}/.pixi/bin/pixi}"

if [[ -n "${SLURM_JOB_ID-}" ]]; then
    echo "检测到 Slurm 作业环境（SLURM_JOB_ID=$SLURM_JOB_ID）。" >&2
    echo "本安装脚本只能在登录节点联网运行，计算节点通常没有外网。" >&2
    exit 1
fi

if [[ ! -x "$ROOT/.pixi/envs/r/bin/Rscript" ]]; then
    echo "找不到 $ROOT/.pixi/envs/r/bin/Rscript；请先软链接复用已安装 .pixi，不要对共享环境执行 pixi install。" >&2
    exit 1
fi

mkdir -p "$LIB" "$DEP"
# 控制登录节点编译并行度，避免打满
export Ncpus="${Ncpus:-2}"
export MAKEFLAGS="-j${Ncpus}"

# 1) 项目内独立 pixi 前缀（与官方模板 .pixi 分离）安装 zlib 与 ImageMagick
if [[ ! -f "$DEP/.pixi/envs/default/include/zlib.h" ]] || \
   ! { "$DEP/.pixi/envs/default/bin/pkg-config" --exists Magick++ || "$DEP/.pixi/envs/default/bin/pkg-config" --exists ImageMagick; }; then
    cd "$DEP"
    if [[ ! -f pixi.toml ]]; then
        "$PIXI_BIN" init
    fi
    "$PIXI_BIN" add zlib imagemagick pkgconfig
fi
PREFIX="$DEP/.pixi/envs/default"
test -f "$PREFIX/include/zlib.h"
export PATH="$PREFIX/bin:${PATH-}"
export PKG_CONFIG_PATH="$PREFIX/lib/pkgconfig:${PKG_CONFIG_PATH-}"
export CPATH="$PREFIX/include:${CPATH-}"
export C_INCLUDE_PATH="$PREFIX/include:${C_INCLUDE_PATH-}"
export CPLUS_INCLUDE_PATH="$PREFIX/include:${CPLUS_INCLUDE_PATH-}"
export LIBRARY_PATH="$PREFIX/lib:${LIBRARY_PATH-}"
export LD_LIBRARY_PATH="$PREFIX/lib:${LD_LIBRARY_PATH-}"
export CPPFLAGS="-I$PREFIX/include ${CPPFLAGS-}"
export LDFLAGS="-L$PREFIX/lib -Wl,-rpath,$PREFIX/lib ${LDFLAGS-}"
export GSEA_GSVA_ZLIB="$PREFIX"
export R_LIBS_USER="$LIB"

# 2) 用官方 r 环境的编译器，把 GSVA 等装进隔离库
# 通过临时脚本设置 Ncpus=2
cat > /tmp/install_gsea_gsva_env_$$.R << 'RS'
lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
lib <- normalizePath(lib)
if (grepl("\\.pixi(/|$)", lib)) stop("Refusing to install into a .pixi path: ", lib)
.libPaths(c(lib, .libPaths()))
if (!identical(normalizePath(.libPaths()[[1]]), lib)) {
    stop("Local library is not first on .libPaths(); aborting to protect pixi")
}
options(repos = c(CRAN = "https://cloud.r-project.org"))
options(Ncpus = 2L)
zlib <- Sys.getenv("GSEA_GSVA_ZLIB")
configure_zlib <- if (nzchar(zlib)) paste0("--with-zlib=", zlib) else NULL
need <- function(p) !requireNamespace(p, quietly = TRUE)
if (need("BiocManager")) install.packages("BiocManager", lib = lib)
if (need("Rhdf5lib")) {
    extra <- if (is.null(configure_zlib)) list() else list(configure.args = configure_zlib)
    do.call(BiocManager::install, c(list("Rhdf5lib", lib = lib, ask = FALSE, update = FALSE), extra))
}
if (need("GSVA")) {
    args <- list("GSVA", lib = lib, ask = FALSE, update = FALSE)
    if (!is.null(configure_zlib)) args$configure.args <- configure_zlib
    do.call(BiocManager::install, args)
}
if (!requireNamespace("GSVA", quietly = TRUE) || !requireNamespace("fgsea", quietly = TRUE)) {
    stop("GSVA or fgsea still unavailable")
}
if (!exists("gsvaParam", envir = asNamespace("GSVA"), inherits = FALSE)) {
    stop("Installed GSVA does not provide gsvaParam()")
}
cat("GSVA ", as.character(packageVersion("GSVA")), " from ", find.package("GSVA"), "\n", sep = "")
cat("fgsea ", as.character(packageVersion("fgsea")), " from ", find.package("fgsea"), "\n", sep = "")
if (grepl("\\.pixi", find.package("GSVA"))) stop("GSVA resolved inside .pixi")
cat("OK\n")
RS

bash "$ROOT/scripts/pixi_run.sh" "$PIXI_BIN" "$ROOT/pixi.toml" r \
    env R_LIBS_USER="$LIB" GSEA_GSVA_ZLIB="$PREFIX" \
        PATH="$PATH" CPATH="${CPATH-}" LIBRARY_PATH="${LIBRARY_PATH-}" \
        LD_LIBRARY_PATH="${LD_LIBRARY_PATH-}" PKG_CONFIG_PATH="${PKG_CONFIG_PATH-}" \
        CPPFLAGS="${CPPFLAGS-}" LDFLAGS="${LDFLAGS-}" \
        "$ROOT/.pixi/envs/r/bin/Rscript" /tmp/install_gsea_gsva_env_$$.R
rm -f /tmp/install_gsea_gsva_env_$$.R
echo "隔离环境已就绪：$LIB 与 $PREFIX"
