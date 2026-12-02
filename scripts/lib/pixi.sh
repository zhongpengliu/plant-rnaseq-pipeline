# 供 run.sh / metadata.sh / install_envs.sh / check_envs.sh 共用：找到 pixi，设置 PIXI 和 PIXI_MANIFEST。
# 查找顺序：环境变量 PIXI_BIN → PATH 中的 pixi → ~/.pixi/bin/pixi。找不到就报错退出。
# 使用前须已设置 SCRIPT_DIR（模板根目录）。
find_pixi() {
    PIXI=${PIXI_BIN:-$(command -v pixi || true)}
    [[ -n $PIXI || ! -x "$HOME/.pixi/bin/pixi" ]] || PIXI="$HOME/.pixi/bin/pixi"
    if [[ -z $PIXI ]]; then
        echo "未找到 pixi：请先安装（https://pixi.sh），或用环境变量 PIXI_BIN 指定其路径。" >&2
        exit 1
    fi
    PIXI_MANIFEST="$SCRIPT_DIR/pixi.toml"
}
