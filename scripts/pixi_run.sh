#!/usr/bin/env bash
# 在 pixi 环境里原样执行一条命令：pixi_run.sh <pixi 可执行文件> <pixi.toml> <环境名> <命令> [参数...]
# 先用 pixi shell-hook 取得该环境的激活脚本，再 exec 目标命令：参数原样传递，不经 pixi 任务 shell 的二次解析，
# 因此规则里的数组、管道、重定向、空格路径都和直接运行一样。用 --as-is：既不修改环境也不更新锁文件，规则运行期间不会求解或安装，并行任务也不会互相争抢。
set -eo pipefail
if (($# < 4)); then
    echo "用法: $0 <pixi> <pixi.toml> <环境名> <命令> [参数...]" >&2
    exit 2
fi
pixi=$1; manifest=$2; environment=$3
shift 3
if [[ ! -f $(dirname -- "$manifest")/pixi.lock ]]; then
    echo "未找到 $(dirname -- "$manifest")/pixi.lock：请先运行 install_envs.sh 创建环境。" >&2
    exit 1
fi
# 不能直接 eval "$(...)"：命令替换失败时 eval 收到空串仍会返回 0，错误会被吞掉。
hook=$("$pixi" shell-hook --manifest-path "$manifest" --environment "$environment" --shell bash --as-is </dev/null) || {
    echo "无法激活 pixi 环境 $environment（$manifest）；请运行 check_envs.sh 查看缺什么。" >&2
    exit 1
}
eval "$hook"
# R refuses a temporary directory containing spaces. The project and the
# configured tool scratch paths may still contain them. Select on this worker.
if [[ $environment == r && ${TMPDIR:-${TMP:-${TEMP:-}}} == *[[:space:]]* ]]; then
    for temp in "${SLURM_TMPDIR:-}" "${TMP:-}" "${TEMP:-}" /tmp; do
        if [[ $temp != *[[:space:]]* && -d $temp && -w $temp && -x $temp ]]; then
            export TMPDIR="$temp" TMP="$temp" TEMPDIR="$temp" TEMP="$temp"
            break
        fi
    done
fi
exec "$@"
