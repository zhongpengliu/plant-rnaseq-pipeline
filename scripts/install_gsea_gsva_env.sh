#!/usr/bin/env bash
# GSEA 和 GSVA 与差异表达共用锁定的 R 环境。
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
exec bash "$root/install_envs.sh" --only r --locked
