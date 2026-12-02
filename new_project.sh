#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir -p -- "$(dirname -- "$1")"
mkdir -- "$1"
cp "$SCRIPT_DIR/config/config.example.yaml" "$1/config.yaml"
cp "$SCRIPT_DIR/config/samples.example.tsv" "$1/samples.tsv"
cp "$SCRIPT_DIR/config/contrasts.example.tsv" "$1/contrasts.tsv"
printf '项目创建完成：%s；修改三个配置文件后运行 run.sh。\n' "$1"
