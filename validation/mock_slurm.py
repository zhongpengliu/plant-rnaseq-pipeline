#!/usr/bin/env python3
"""Local Slurm CLI double for contract tests. Never contact a cluster."""
import json
import os
from pathlib import Path
import subprocess
import sys


args = sys.argv[1:]
cmd = Path(sys.argv[0]).name
env = os.environ.copy()
root = Path(env["TEST_SLURM_ROOT"])
hosts = ["node01", "node02"]
with (root / "scheduler.jsonl").open("a") as handle:
    print(json.dumps([cmd, *args]), file=handle)


def opt(name):
    return next(x.split("=", 1)[1] for x in args if x.startswith("--" + name + "="))


internal = env.get("TEST_INTERNAL") == "1"
if internal and cmd in ("sbatch", "srun"):
    assert not any(x.startswith("--mem") for x in args), args
    assert not any(k.startswith(("SBATCH_MEM", "SLURM_MEM_", "SRUN_MEM")) for k in env)

if cmd == "scontrol":
    assert args == ["show", "hostnames", "node[01-02]"]
    print(*hosts, sep="\n")
elif cmd == "sbatch":
    assert "SLURM_JOB_ID" not in env
    assert opt("nodes") == opt("ntasks") == "2"
    assert opt("ntasks-per-node") == "1"
    script = sys.stdin.read()
    (root / "submitted.sh").write_text(script)
    if env.get("TEST_DENY_SUBMIT"):
        sys.exit(42)
    if env.get("TEST_CONFIG_DRIFT"):
        with (Path(opt("chdir")) / "config.yaml").open("a") as cfg:
            cfg.write("\n# changed after submission\n")
    env.update(SLURM_JOB_ID="987", SLURM_JOB_NODELIST="node[01-02]",
               SLURM_JOB_CPUS_PER_NODE=opt("cpus-per-task") + "(x2)",
               SLURM_JOB_PARTITION="lab", SLURM_MEM_PER_NODE=env["TEST_NODE_MEMORY"] if internal else opt("mem").removesuffix("M"))
    print("Submitted batch job 987", flush=True)
    sys.exit(subprocess.run(["bash"], input=script, text=True, cwd=opt("chdir"), env=env).returncode)
elif cmd == "srun":
    assert env["SLURM_JOB_ID"] == "987"
    assert "--exclusive" in args and "--exact" in args
    assert "--export=ALL" in args
    threads = int(opt("cpus-per-task"))
    assert threads == int(env["OMP_NUM_THREADS"]) == int(env["OPENBLAS_NUM_THREADS"])
    assert 0 < threads <= int(env["TEST_NODE_CPU"])
    if not internal:
        assert 0 < int(opt("mem").removesuffix("M")) <= int(env["TEST_NODE_MEMORY"])
    worker = args[args.index("/bin/bash"):]
    env["SLURM_STEP_ID"] = str(os.getpid())
    if opt("job-name") == "shared-check":
        assert opt("nodes") == opt("ntasks") == "2"
        assert opt("ntasks-per-node") == "1"
        for host in hosts:
            if env.get("TEST_MISSING_INPUT") == host:
                inputs = Path(worker[2]) / "inputs"
                data = inputs.read_bytes()
                # The second node sees a different mount for an existing read.
                assert b"LL-1-1_1.fq.gz" in data and b"genome.fa" in data
                assert b"results/aligned/LL-1-1.bam" not in data
                inputs.write_bytes(data.replace(b"LL-1-1_1.fq.gz", b"invisible-read.fq.gz"))
            if env.get("TEST_HIDE_NODE") != host:
                subprocess.run(worker, check=True, env=dict(env, SLURMD_NODENAME=host))
        sys.exit(0)
    assert opt("nodes") == opt("ntasks") == "1"
    host = opt("nodelist")
    assert host in hosts
    if env.get("TEST_RETRY_RULE") == opt("job-name") and not (root / "retry").exists():
        (root / "retry").touch()
        sys.exit(72)
    if env.get("TEST_FAIL_RULE") == opt("job-name"):
        sys.exit(17)
    env["SLURMD_NODENAME"] = host
    os.execve(worker[0], worker, env)
else:
    sys.exit(f"unexpected command: {cmd}")
