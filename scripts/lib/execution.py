"""Single-controller execution, locally or inside one homogeneous Slurm allocation."""
from dataclasses import dataclass
import math
import os
import re
import shlex
import shutil
import subprocess

from .slurm_memory import check_grant


def add_options(parser):
    group = parser.add_argument_group("调度方式（命令行优先于配置）")
    mode = group.add_mutually_exclusive_group()
    mode.add_argument("--executor", choices=("local", "slurm"), help="默认 local，Slurm 可用 --slurm")
    mode.add_argument("--slurm", dest="executor", action="store_const", const="slurm",
                      help="一次申请多个节点，已有作业里复用当前分配")
    mode.add_argument("--local", dest="executor", action="store_const", const="local",
                      help="仅在当前节点运行，不使用 Slurm")
    group.add_argument("--cores", type=int, help="本地总线程数")
    group.add_argument("--memory-gb", type=float, help="本地内存预算（GiB）")
    group.add_argument("--memory-mode", choices=("explicit", "internal"),
                       help="explicit 向 Slurm 申请内存，internal 仅在流程内预算并核验站点配额")
    group.add_argument("--nodes", type=int, help="Slurm 节点数")
    group.add_argument("--cpus-per-node", "--cores-per-node", type=int, help="Slurm 每节点 CPU 数")
    group.add_argument("--memory-gb-per-node", "--mem-gb-per-node", type=float,
                       help="Slurm 每节点内存预算（GiB）")
    for flag, help_text in (("partition", "分区"), ("account", "计费账户"),
                            ("qos", "服务等级"), ("time", "时限，如 24:00:00")):
        group.add_argument("--" + flag, help="Slurm " + help_text)
    group.add_argument("--retries", type=int, help="Slurm 任务失败后的额外重试次数，默认 0")
    group.add_argument("--wait", action="store_true", help="等待 sbatch 作业结束，返回作业退出状态")


def positive(value, label):
    if type(value) is not int or value < 1:
        raise ValueError(f"{label} 必须是正整数。")
    return value


def memory_mb(gb):
    if (type(gb) not in (float, int) or not math.isfinite(gb) or
            gb < 1 / 1024 or not math.isfinite(gb * 1024)):
        raise ValueError("内存必须是有限的正数，最小 1 MiB。")
    return int(gb * 1024)


@dataclass(frozen=True)
class Budget:
    backend: str
    nodes: int
    cpus: int
    memory_mb: int
    options: tuple = ()
    retries: int = 0
    memory_mode: str = "explicit"

    @property
    def slurm(self):
        return self.backend == "slurm"

    @property
    def cores(self):
        return self.nodes * self.cpus

    @property
    def total_mb(self):
        return self.nodes * self.memory_mb

    def describe(self):
        return (f"{self.backend} | {self.nodes} 节点 × 每节点 {self.cpus} CPU、{self.memory_mb} MiB"
                f" | 合计 {self.cores} CPU、{self.total_mb} MiB | 内存模式 {self.memory_mode}")

    def batch_command(self, project, wait):
        return ["sbatch", "--job-name=plant-rnaseq", f"--nodes={self.nodes}",
                f"--ntasks={self.nodes}", "--ntasks-per-node=1", f"--cpus-per-task={self.cpus}",
                *([f"--mem={self.memory_mb}M"] if self.memory_mode == "explicit" else []),
                f"--chdir={project}", "--output=logs/slurm-%j.log",
                "--export=ALL", *self.options, *(["--wait"] if wait else [])]

    def metadata(self, hosts):
        data = {"executor": self.backend, "nodes": self.nodes, "cpus_per_node": self.cpus,
                "memory_mb_per_node": self.memory_mb}
        if self.slurm:
            data.update(hosts=hosts, job_id=os.environ["SLURM_JOB_ID"],
                        partition=os.environ.get("SLURM_JOB_PARTITION"), steps="steps.jsonl",
                        retries=self.retries, memory_mode=self.memory_mode)
        return data


def resolve_budget(args, cfg):
    mode = args.executor or cfg.get("executor", "local")
    res = cfg.get("resources")
    if not isinstance(res, dict):
        raise ValueError("配置缺少 resources 字段。")
    flags = ("memory_mode", "nodes", "cpus_per_node", "memory_gb_per_node", "partition", "account", "qos", "time", "retries")
    if mode == "local":
        if args.wait or any(getattr(args, key) is not None for key in flags):
            raise ValueError("集群参数仅适用于 --slurm，当前选择了 local。")
        cpu = args.cores if args.cores is not None else res.get("cores")
        gb = args.memory_gb if args.memory_gb is not None else res.get("total_memory_gb")
        return Budget(mode, 1, positive(cpu, "cores"), memory_mb(gb))
    if mode != "slurm":
        raise ValueError("executor 仅支持 local 或 slurm。")
    if args.cores is not None or args.memory_gb is not None:
        raise ValueError("Slurm 模式请用 --cpus-per-node 和 --memory-gb-per-node 指定每节点预算。")
    slurm = cfg.get("slurm", {})
    if not isinstance(slurm, dict) or set(slurm).difference(flags):
        raise ValueError("slurm 应为配置表，只支持 " + ", ".join(flags) + "。")

    def setting(key, default=None):
        cli = getattr(args, key)
        return slurm.get(key, default) if cli is None else cli

    nodes = positive(setting("nodes", 1), "slurm.nodes")
    cpus = positive(setting("cpus_per_node", res.get("cores")), "slurm.cpus_per_node")
    mem = memory_mb(setting("memory_gb_per_node", res.get("total_memory_gb")))
    opts = []
    for key in ("partition", "account", "qos", "time"):
        value = setting(key)
        if value is None or value == "":
            continue
        pattern = r"(?:[0-9]+-)?[0-9]+(?::[0-9]{1,2}){0,2}" if key == "time" else r"[a-zA-Z0-9_.][a-zA-Z0-9_.,+-]*"
        if not isinstance(value, str) or not re.fullmatch(pattern, value):
            raise ValueError(f"slurm.{key} 无效，时间请写成带引号的字符串，例如 \"24:00:00\"。")
        opts.append(f"--{key}={value}")
    retries = setting("retries", 0)
    if type(retries) is not int or retries < 0:
        raise ValueError("slurm.retries 必须是非负整数。")
    policy = setting("memory_mode", "explicit")
    if policy not in ("explicit", "internal"):
        raise ValueError("slurm.memory_mode 只支持 explicit 或 internal。")
    return Budget(mode, nodes, cpus, mem, tuple(opts), retries, policy)


def expand_cpus(spec, nodes):
    """SLURM_JOB_CPUS_PER_NODE is a list, e.g. 64(x2),32."""
    result = []
    for field in spec.split(","):
        match = re.fullmatch(r"([1-9][0-9]*)(?:\(x([1-9][0-9]*)\))?", field.strip())
        if not match or int(match[2] or 1) > nodes - len(result):
            raise ValueError(f"SLURM_JOB_CPUS_PER_NODE 无效或节点数不符：{spec!r}")
        result.extend([int(match[1])] * int(match[2] or 1))
    if len(result) != nodes:
        raise ValueError("SLURM_JOB_CPUS_PER_NODE 与指定节点数不符。")
    return result


def allocation_hosts(budget):
    """Check what was actually granted. Never assume a missing limit means unlimited."""
    env = os.environ
    if not re.fullmatch(r"[0-9]+", env.get("SLURM_JOB_ID", "")):
        raise ValueError("请从有效的 Slurm 作业运行。")
    if env.get("SLURM_STEP_ID") not in (None, "batch", "extern"):
        raise ValueError("请在 sbatch 脚本或 salloc 的控制 shell 中启动一次，勿用 srun 启动主控。")
    if any(not shutil.which(t) for t in ("srun", "scontrol")):
        raise ValueError("计算节点需要 srun 和 scontrol，请先加载集群的 Slurm 环境。")
    nodelist = env.get("SLURM_JOB_NODELIST")
    if not nodelist:
        raise ValueError("缺少 SLURM_JOB_NODELIST。")
    result = subprocess.run(["scontrol", "show", "hostnames", nodelist],
                            text=True, capture_output=True, timeout=30)
    if result.returncode:
        raise ValueError("无法展开 Slurm 已分配节点：" + result.stderr.strip())
    hosts = result.stdout.splitlines()
    if (len(hosts) != budget.nodes or len(set(hosts)) != len(hosts)
            or any(not re.fullmatch(r"[a-zA-Z0-9._-]+", host) for host in hosts)):
        raise ValueError(f"需要 {budget.nodes} 个独立节点，Slurm 节点列表为 {hosts!r}。")
    cpus = expand_cpus(env.get("SLURM_JOB_CPUS_PER_NODE", ""), budget.nodes)
    if min(cpus) < budget.cpus:
        raise ValueError(f"每节点需要 {budget.cpus} CPU，实际分配为 {cpus}。")
    check_grant(budget, hosts, cpus, env)
    return hosts


def submit(batch_cmd, root, cfg_path, argv, config_digest):
    """Re-enter the launcher once on the batch host. All paths must be shared."""
    if not shutil.which("sbatch"):
        raise ValueError("未找到 sbatch。请在 Slurm 提交节点运行，或使用 --local。")
    # Drop the submitter's relative config argument and --wait. Reuse the
    # remaining options, including the selected partial mode, without eval.
    rest = []
    it = iter(argv)
    for arg in it:
        if arg == "--config":
            next(it)
        elif arg != "--wait" and not arg.startswith("--config="):
            rest.append(arg)
    launcher = ["bash", str(root / "run.sh"), "--config", str(cfg_path), *rest]
    lines = [
        "#!/bin/bash", "set -euo pipefail", "umask 077",
        'test -n "$SLURM_JOB_ID" || exit 2',
        "export PIXI_BIN=" + shlex.quote(os.environ["PIXI_BIN"]),
        "export PLANT_SUBMITTED_CONFIG_SHA256=" + config_digest,
        "exec " + shlex.join(launcher),
    ]
    (cfg_path.parent / "logs").mkdir(exist_ok=True)
    print("批处理日志：" + str(cfg_path.parent / "logs/slurm-<jobid>.log"), flush=True)
    # Slurm opens the stdout file before starting Bash. Protect it at submission, too.
    previous = os.umask(0o077)
    try:
        # CLI defaults set by a submission host must not silently request memory.
        env = os.environ.copy()
        if not any(opt.startswith("--mem=") for opt in batch_cmd):
            for key in list(env):
                if key.startswith(("SBATCH_MEM", "SRUN_MEM", "SLURM_MEM_")):
                    env.pop(key)
        return subprocess.run(batch_cmd, input="\n".join(lines) + "\n", text=True, env=env).returncode
    finally:
        os.umask(previous)
