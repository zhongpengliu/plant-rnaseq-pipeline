#!/usr/bin/env bash
# 从指定 pixi 环境读取 emapper 版本，拼出 OrgDB 的 annotation-source 标签。
# 用法: detect_emapper_source.sh <pixi> <pixi.toml> <环境名> <source_prefix> <fallback>
# 标准输出只打印最终标签；检测说明写入标准错误，由调用方一并记入任务日志。
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "用法: $0 <pixi> <pixi.toml> <环境名> <source_prefix> <fallback>" >&2
  exit 2
fi

pixi=$1
manifest=$2
environment=$3
source_prefix=$4
fallback=$5
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
# 在该环境里运行命令；参数原样传递。
in_env() { bash "$here/pixi_run.sh" "$pixi" "$manifest" "$environment" "$@"; }

extract_version() {
  printf '%s\n' "$1" | grep -Eo '[0-9]+(\.[0-9]+)+([.-][A-Za-z0-9]+)?' | head -n 1 || true
}

version_text="$(in_env emapper.py --version 2>&1 || true)"
detected_version="$(extract_version "$version_text")"
if [[ -z "$detected_version" ]]; then
  version_text="$(in_env python -c '
import importlib.metadata as m
for name in ("eggnog-mapper", "eggnogmapper"):
    try:
        print(m.version(name))
        break
    except Exception:
        pass
' 2>/dev/null || true)"
  detected_version="$(extract_version "$version_text")"
fi

if [[ -n "$detected_version" ]]; then
  result="${source_prefix}${detected_version}"
  echo "OrgDB 注释来源：运行时检测到 $result" >&2
  printf '%s\n' "$result"
else
  echo "警告：未能从 pixi 环境 $environment 读取 emapper 版本，回退到 $fallback" >&2
  printf '%s\n' "$fallback"
fi
