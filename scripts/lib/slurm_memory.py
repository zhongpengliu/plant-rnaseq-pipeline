"""Read node grants, never infer an individual grant from a cluster-wide sum."""
import os
from pathlib import Path
import re
import subprocess
import sys


def _field(text, key):
    hit = re.search(r"(?:^|\s)" + key + r"=(\d+)([KMGT]?)(?:i?B)?(?=\s|$)", text, re.I)
    if not hit:
        return None
    return int(hit[1]) * {"K": 1, "": 1024, "M": 1024, "G": 1024**2, "T": 1024**3}[hit[2].upper()] // 1024


def _show(kind, identity):
    result = subprocess.run(["scontrol", "-o", "show", kind, identity],
                            capture_output=True, text=True, timeout=30)
    if result.returncode:
        raise ValueError(f"无法核验 Slurm 内存分配：{result.stderr.strip()}")
    return result.stdout


def check_grant(budget, hosts, cpus, env):
    grants = []
    for name, factor in (("SLURM_MEM_PER_NODE", 1), ("SLURM_MEM_PER_CPU", min(cpus))):
        if env.get(name):
            if not env[name].isdigit():
                raise ValueError(f"{name} 的内存值无效。")
            grants.append(int(env[name]) * factor)
    if not grants and budget.memory_mode == "internal":
        row = _show("job", env["SLURM_JOB_ID"])
        for key, factor in (("MinMemoryNode", 1), ("MinMemoryCPU", min(cpus))):
            size = _field(row, key)
            if size is not None:
                grants.append(size * factor)
    if not grants:
        raise ValueError("无法确认已分配内存，请核对站点默认配额和 scontrol 的逐节点分配。")
    # A Slurm zero indicates all node memory. Bound internal mode by each
    # node's configured capacity, not by an average across the allocation.
    if budget.memory_mode == "internal" and not any(grants):
        for host in hosts:
            capacity = _field(_show("node", host), "RealMemory")
            if not capacity:
                raise ValueError(f"无法确认节点 {host} 的内存上限。")
            grants.append(capacity)
    floor = min((g for g in grants if g > 0), default=0)
    if floor and floor < budget.memory_mb:
        raise ValueError(f"每节点需要 {budget.memory_mb} MiB，Slurm 仅分配 {floor} MiB。")
    return floor


def limits(proc=Path("/proc/self/cgroup"), root=Path("/sys/fs/cgroup"), job_only=False):
    """Collect visible cgroup v1/v2 caps. Ignore a probe step's own small quota."""
    if not proc.is_file():
        return
    for row in proc.read_text().splitlines():
        _, subsystems, rel = row.split(":", 2)
        if subsystems == "":
            base, key = root, "memory.max"
        elif "memory" in subsystems.split(","):
            base, key = root / "memory", "memory.limit_in_bytes"
        else:
            continue
        parts = list(Path(os.path.normpath("/" + rel.lstrip("/"))).parts[1:])
        if job_only:
            parts = parts[:next((i for i, p in enumerate(parts) if p.startswith("step_")), len(parts))]
        for n in range(len(parts)+1):
            cap = base.joinpath(*parts[:n], key)
            try:
                value = cap.read_text().strip()
            except FileNotFoundError:
                continue
            if value.isdigit():
                yield int(value) // (1024*1024)


if __name__ == "__main__":
    requested = int(sys.argv[1])
    available = min(limits(job_only=sys.argv[2] == "probe"), default=None)
    if available is not None and requested > available:
        raise SystemExit(f"{os.getenv('SLURMD_NODENAME')} cgroup 限额 {available} MiB 低于预算 {requested} MiB，请调低并核实实际资源。")
