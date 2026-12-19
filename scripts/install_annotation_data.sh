#!/usr/bin/env bash
# Bioconda 的两个数据包只包含安装脚本。镜像源不可用时，从对应的
# BioContainers 镜像中只提取该版本的 R 包，按 OCI 层摘要验证。
set -euo pipefail
library=${CONDA_PREFIX:?请在 Pixi r 环境中运行}/lib/R/library
cache=${RNASEQ_BIOCONTAINERS_CACHE:-"$CONDA_PREFIX/../../sources"}
install_data() (
    package=$1
    sqlite=${package%.db}.sqlite
    image=bioconductor-${package,,}
    digest=$2
    if [[ -s "$library/$package/extdata/$sqlite" && -s "$library/$package/DESCRIPTION" ]]; then
        exit 0
    fi
    if [[ -e "$library/$package" ]]; then
        echo "R 数据包不完整，请检查 $library/$package" >&2
        exit 1
    fi
    mkdir -p "$cache"
    archive="$cache/$image.tar.gz"
    staging=$(mktemp -d "$library/.annotation.XXXXXX")
    trap 'rm -rf -- "$staging"' EXIT
    if [[ ! -s "$archive" ]]; then
        echo "[下载] BioContainers $image:3.22.0--r45hdfd78af_0" >&2
        curl --proto '=https' -fsSL --retry 3 \
            "https://quay.io/v2/biocontainers/$image/blobs/sha256:$digest" -o "$staging/layer"
        printf '%s  %s\n' "$digest" "$staging/layer" | sha256sum --check -
        mv "$staging/layer" "$archive"
    else
        printf '%s  %s\n' "$digest" "$archive" | sha256sum --check -
    fi
    tar -xzf "$archive" -C "$staging" --no-same-owner --no-same-permissions \
        --strip-components=5 "usr/local/lib/R/library/$package/"
    grep -Fx "Package: $package" "$staging/$package/DESCRIPTION"
    grep -Fx 'Version: 3.22.0' "$staging/$package/DESCRIPTION"
    test -s "$staging/$package/extdata/$sqlite"
    mv -T "$staging/$package" "$library/$package"
)
install_data GO.db 4690bcda991785be3a8587a9be215a99372e4736be8ca153651fc8c6e476341b
install_data org.Hs.eg.db 2effac6150421b9698b28aeec5a366eb7804f65dfd7effbe6e5cce5f085c5f2f
