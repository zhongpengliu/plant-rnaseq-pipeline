#!/usr/bin/env bash
# 用 pixi 按 pixi.toml 创建或补装环境（Linux x86_64）。可重复运行：已装好的部分不会重装。
# 首次运行会生成 pixi.lock；--locked 要求严格按现有 pixi.lock 安装，锁文件与清单不一致时报错。
# 本脚本不下载 eggNOG 数据库。
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
ONLY_ENV=""
locked=""
while (($#)); do
    case "$1" in
        --only) ONLY_ENV=$2; shift 2 ;;
        --locked) locked=--locked; shift ;;
        --help|-h) echo 'Usage: install_envs.sh [--only workflow|tools|r|eggnog5|eggnog7] [--locked]'; exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 2 ;;
    esac
done
case "$ONLY_ENV" in
    ''|workflow|tools|r|eggnog5|eggnog7) ;;
    *) echo "Unknown environment: $ONLY_ENV" >&2; exit 2 ;;
esac
find_pixi

# 在指定 pixi 环境里运行命令：in_env <环境名> <命令> [参数...]
in_env() { bash "$SCRIPT_DIR/scripts/pixi_run.sh" "$PIXI" "$PIXI_MANIFEST" "$@"; }

for name in workflow tools r eggnog5 eggnog7; do
    [[ -z $ONLY_ENV || $name == "$ONLY_ENV" ]] || continue
    printf '[安装] %s\n' "$name"
    # 由 pixi 执行依赖包声明的安装后脚本，完成数据包等需要的安装步骤。
    # $locked 为空时不传参数。
    "$PIXI" install --manifest-path "$PIXI_MANIFEST" --environment "$name" \
        --run-post-link-scripts $locked
    # 以下两个环境还有 conda 之外的固定来源软件；每次都检查，安装中断后重跑即可续上。
    if [[ $name == eggnog7 ]]; then
        # eggNOG-mapper v3 不是 Bioconda 包：按官方标签源码安装，并校验压缩包 sha256。
        in_env eggnog7 python -m pip install --no-build-isolation --no-deps \
            'eggnog-mapper @ https://codeload.github.com/eggnogdb/eggnog-mapper/tar.gz/refs/tags/v3.0.0-beta6#sha256=dd01913f7790b2342b7a94b3695254d537986c7226fdb6a42a13e1b3589f5b38'
    fi
    if [[ $name == r ]]; then
        # Conda 的 WGCNA 1.73 二进制包要求旧 R/Bioconductor；从 CRAN 编译可保留当前固定版本。
        # 指定环境自身的 library，避免把包装进用户目录，或误用用户目录里同名的包。
        prefix=$(in_env r bash -c 'printf %s "$CONDA_PREFIX"')
        installed=$(in_env r Rscript --vanilla -e \
            'cat(tryCatch(as.character(packageVersion("WGCNA", lib.loc=file.path(Sys.getenv("CONDA_PREFIX"), "lib/R/library"))), error=function(e) "missing"))')
        if [[ $installed != 1.73 ]]; then
            mkdir -p "$SCRIPT_DIR/.pixi/sources"
            source_file="$SCRIPT_DIR/.pixi/sources/WGCNA_1.73.tar.gz"
            in_env r curl --fail --location --retry 3 \
                'https://cran.r-project.org/src/contrib/Archive/WGCNA/WGCNA_1.73.tar.gz' -o "$source_file"
            printf '%s  %s\n' 'e8a0a367a93190dd9f738578a82d31856e004b9de46d2775e4ed0f44a95063ce' "$source_file" | sha256sum --check -
            R_LIBS_USER='' R_LIBS_SITE='' in_env r R CMD INSTALL --library="$prefix/lib/R/library" "$source_file"
        fi
        R_LIBS_USER='' R_LIBS_SITE='' in_env r Rscript --vanilla -e \
            'library(WGCNA); stopifnot(packageVersion("WGCNA") == "1.73"); cat("[OK] WGCNA 1.73 已安装并可加载。\n")'
    fi
done
echo "[完成] 请运行 bash check_envs.sh 复核；pixi.lock 请随模板一起保存。"
