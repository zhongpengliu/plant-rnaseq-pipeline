"""Resource accounting and execution for single-node steps in one Slurm job."""
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import time


class Nodes:
    """Reserve CPU and memory on the *same* node. Wait only for fragmentation."""

    def __init__(self, hosts, cpus, memory_mb):
        self.cpus, self.memory = cpus, memory_mb
        self.free = {host: (cpus, memory_mb) for host in hosts}
        self.changed = threading.Condition()
        self.cancelled = False

    def validate(self, cpus, memory_mb):
        if not (0 < cpus <= self.cpus and 0 < memory_mb <= self.memory):
            raise ValueError(f"任务申请 {cpus} CPU、{memory_mb} MiB，单节点限制为 "
                             f"{self.cpus} CPU、{self.memory} MiB。请修改 resources 或节点预算。")

    def cancel(self):
        with self.changed:
            self.cancelled = True
            self.changed.notify_all()

    @contextmanager
    def reserve(self, cpus, memory_mb):
        self.validate(cpus, memory_mb)
        with self.changed:
            while True:
                if self.cancelled:
                    raise RuntimeError("Slurm 调度已取消。")
                # Spread across eligible nodes, with deterministic tie breaking.
                candidates = [h for h, (c, m) in self.free.items() if c >= cpus and m >= memory_mb]
                if candidates:
                    host = max(candidates, key=self.free.get)
                    c, m = self.free[host]
                    self.free[host] = c - cpus, m - memory_mb
                    break
                self.changed.wait()
        try:
            yield host
        finally:
            with self.changed:
                c, m = self.free[host]
                self.free[host] = c + cpus, m + memory_mb
                self.changed.notify_all()


# Snakemake's local shell normally sets these to the rule's effective threads.
THREAD_ENV = ("OMP_NUM_THREADS", "GOTO_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def step_environment(threads):
    env = os.environ.copy()
    # Do not leak allocation-wide placement defaults into single-task srun.
    for key in ("SLURM_NTASKS", "SLURM_NPROCS", "SLURM_NTASKS_PER_NODE", "SLURM_TASKS_PER_NODE",
                "SLURM_NTASKS_PER_CORE", "SLURM_NTASKS_PER_SOCKET", "SLURM_MEM_PER_CPU",
                "SLURM_MEM_PER_NODE", "SLURM_CPUS_PER_TASK", "SLURM_TRES_PER_TASK",
                "SLURM_CPU_BIND", "SLURM_CPU_BIND_TYPE", "SLURM_CPU_BIND_LIST", "SLURM_EXPORT_ENV",
                "PLANT_SLURM_CONTEXT", "PLANT_SUBMITTED_CONFIG_SHA256"):
        env.pop(key, None)
    for key in list(env):
        if key.startswith(("SBATCH_MEM", "SRUN_MEM", "SLURM_MEM_")):
            env.pop(key)
    env.update({key: str(threads) for key in THREAD_ENV})
    return env


# Read the script from shared storage, never from stdin. This preserves pipelines,
# multi-line shell fragments, Bash arrays and commands larger than ARG_MAX.
STEP_HEADER = r"""#!/bin/bash
set -euo pipefail
if [[ "$SLURMD_NODENAME" != "$1" ]]; then
    echo "Slurm node mismatch: $SLURMD_NODENAME != $1" >&2
    exit 1
fi
printf '%s\t%s\n' "$SLURMD_NODENAME" "$SLURM_STEP_ID" > "$0.started"
shift
"""


class Steps:
    def __init__(self, hosts, cpus, memory_mb, run_dir, tmp_dir, memory_mode="explicit"):
        self.internal = memory_mode == "internal"
        self.limit_script = str(Path(__file__).resolve().parents[2] / "lib/slurm_memory.py")
        self.tmp_dir = tmp_dir
        self.nodes = Nodes(hosts, cpus, memory_mb)
        self.run_dir = Path(run_dir)
        self.events = self.run_dir / "steps.jsonl"
        self.events.touch(exist_ok=False)
        self.lock = threading.Lock()
        self.running = set()

    def _memory(self, mb):
        return [] if self.internal else [f"--mem={mb}M"]

    def check_shared_paths(self, root, config, pixi, inputs):
        """Fail before removing existing outputs if a node cannot see the project."""
        hosts = set(self.nodes.free)
        size = len(hosts)
        with tempfile.TemporaryDirectory(dir=self.run_dir, prefix="probe-") as work:
            # Share one NUL-delimited list instead of a potentially huge argv.
            (Path(work) / "ready").mkdir()
            with (Path(work) / "inputs").open("wb") as handle:
                for path in sorted(inputs):
                    handle.write(os.fsencode(path) + b"\0")
            args = ["srun", "--exact", "--exclusive", f"--nodes={size}", f"--ntasks={size}",
                    "--ntasks-per-node=1", "--cpus-per-task=1", "--kill-on-bad-exit=1",
                    *self._memory(min(128, self.nodes.memory)), "--job-name=shared-check",
                    "--export=ALL", f"--chdir={Path.cwd()}", "/bin/bash",
                    str(Path(__file__).with_name("check_shared.sh")), work, root, config,
                    pixi, sys.executable, self.tmp_dir, str(self.nodes.memory if self.internal else 0)]
            subprocess.run(args, check=True, env=step_environment(1), stdin=subprocess.DEVNULL)
            ready = {item.name for item in (Path(work) / "ready").iterdir()}
            if ready != hosts:
                raise RuntimeError(f"Slurm 共享目录检查失败，预期节点 {sorted(hosts)}，"
                                   f"可写节点 {sorted(ready)}。")

    def cancel(self):
        with self.lock:
            self.nodes.cancel()
            for process in self.running:
                if process.poll() is None:
                    process.terminate()

    def execute(self, job_id, rule, command, threads, memory_mb, log, attempt):
        with self.nodes.reserve(threads, memory_mb) as host:
            with tempfile.TemporaryDirectory(dir=self.run_dir, prefix=f"step-{job_id}-") as work:
                script = Path(work) / "task.sh"
                guard = ""
                if self.internal:
                    import shlex
                    guard = shlex.join([sys.executable, self.limit_script, str(memory_mb), "step"]) + "\n"
                script.write_text(STEP_HEADER + guard + command + "\n")
                args = ["srun", "--exact", "--exclusive", "--nodes=1", "--ntasks=1",
                        f"--nodelist={host}", f"--cpus-per-task={threads}", *self._memory(memory_mb),
                        f"--job-name={rule}", "--export=ALL", f"--chdir={Path.cwd()}",
                        "/bin/bash", str(script), host]
                print(f"[Slurm {host}] {rule} #{job_id} | {threads} CPU, {memory_mb} MiB | attempt {attempt}",
                      file=sys.stderr, flush=True)
                env = step_environment(threads)
                env.update(TMPDIR=self.tmp_dir, TMP=self.tmp_dir, TEMPDIR=self.tmp_dir, TEMP=self.tmp_dir)
                event = dict(job=job_id, rule=rule, log=log, node=host, threads=threads, attempt=attempt,
                             memory_mode="internal" if self.internal else "explicit",
                             memory_mb=memory_mb, started=datetime.now(timezone.utc).isoformat(),
                             returncode=None)
                start = time.monotonic()
                process = None
                try:
                    with self.lock:
                        if self.nodes.cancelled:
                            raise RuntimeError("Slurm 调度已取消。")
                        process = subprocess.Popen(args, env=env, stdin=subprocess.DEVNULL)
                        self.running.add(process)
                    status = process.wait()
                    event["returncode"] = status
                    if status:
                        raise subprocess.CalledProcessError(status, args)
                finally:
                    event["finished"] = datetime.now(timezone.utc).isoformat()
                    event["wall_seconds"] = round(time.monotonic() - start, 3)
                    marker = Path(str(script) + ".started")
                    if marker.is_file():
                        fields = marker.read_text().rstrip("\n").split("\t")
                        if len(fields) == 2:
                            event["worker"], event["step_id"] = fields
                    with self.lock:
                        self.running.discard(process)
                        with self.events.open("a", encoding="utf-8") as handle:
                            print(json.dumps(event, ensure_ascii=False), file=handle)
