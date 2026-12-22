"""Portable resource/placement tests plus the real Snakefile with isolated Slurm and tool doubles."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from threading import Event
import unittest
from unittest.mock import patch

import orchestration_smoke

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/executors"))
from lib.execution import Budget, add_options, allocation_hosts, expand_cpus, resolve_budget
from snakemake_executor_plugin_plant_slurm.steps import Nodes


def budget(command, **fields):
    cfg = dict(resources={"cores": 8, "total_memory_gb": 32}, **fields)
    parser = argparse.ArgumentParser()
    add_options(parser)
    return resolve_budget(parser.parse_args(command.split()), cfg)


class Resources(unittest.TestCase):
    def test_defaults_and_overrides(self):
        self.assertEqual(budget(""), Budget("local", 1, 8, 32768))
        self.assertEqual(budget("--local --cores 3 --memory-gb 1.5", executor="slurm"),
                         Budget("local", 1, 3, 1536))
        slurm = dict(nodes=2, cpus_per_node=64, memory_gb_per_node=256, partition="cpu")
        b = budget("", executor="slurm", slurm=slurm)
        self.assertEqual((b.cores, b.total_mb), (128, 524288))
        self.assertEqual(b.batch_command("/shared", True), [
            "sbatch", "--job-name=plant-rnaseq", "--nodes=2", "--ntasks=2", "--ntasks-per-node=1",
            "--cpus-per-task=64", "--mem=262144M", "--chdir=/shared", "--output=logs/slurm-%j.log",
            "--export=ALL", "--partition=cpu", "--wait"])
        override = budget("--slurm --nodes 3 --cores-per-node 32 --memory-gb-per-node 64 --time 2-04:00:00",
                          slurm=slurm)
        self.assertEqual((override.cores, override.total_mb), (96, 196608))
        self.assertIn("--time=2-04:00:00", override.options)

    def test_invalid_settings(self):
        for opts in ("--slurm --nodes 0", "--slurm --retries -1", "--slurm --cpus-per-node -1", "--memory-gb inf",
                     "--slurm --memory-gb-per-node nan", "--slurm --memory-gb-per-node -0.01",
                     "--nodes 2", "--wait", "--slurm --cores 64", "--slurm --memory-gb 128",
                     "--slurm --partition=--wrap=oops", "--slurm --time foo"):
            with self.subTest(options=opts), self.assertRaises(ValueError):
                budget(opts)
        for options in (dict(nodes=True), dict(memory_gb_per_node=False), dict(cpus_per_node=1.5),
                        dict(wrong_flag=2), dict(time=3600)):
            with self.subTest(options=options), self.assertRaises(ValueError):
                budget("--slurm", slurm=options)
        with self.assertRaises(ValueError):
            budget("", executor="bad")

    def test_cpu_list_and_overallocation(self):
        self.assertEqual(expand_cpus("64(x2),32", 3), [64, 64, 32])
        for value in ("", "64(x0)", "2(x3)", "64", "32x2", "0,64", "-1,8"):
            with self.assertRaises(ValueError):
                expand_cpus(value, 2)
        grant = dict(SLURM_JOB_ID="100", SLURM_JOB_NODELIST="n[1-2]",
                     SLURM_JOB_CPUS_PER_NODE="16,32", SLURM_MEM_PER_NODE="4096")
        b = Budget("slurm", 2, 16, 4096)
        with patch("lib.execution.shutil.which", return_value="/bin/example"), \
                patch("lib.execution.subprocess.run") as control:
            control.return_value.returncode = 0
            control.return_value.stdout = "n1\nn2\n"
            with patch.dict(os.environ, grant, clear=True):
                self.assertEqual(allocation_hosts(b), ["n1", "n2"])
                del os.environ["SLURM_MEM_PER_NODE"]
                os.environ["SLURM_MEM_PER_CPU"] = "256"
                self.assertEqual(allocation_hosts(b), ["n1", "n2"])
            for change in (dict(SLURM_JOB_CPUS_PER_NODE="32,8"), dict(SLURM_MEM_PER_NODE="4095"),
                           dict(SLURM_MEM_PER_NODE=""), dict(SLURM_STEP_ID="0"),
                           dict(SLURM_JOB_NODELIST=""), dict(SLURM_JOB_ID="")):
                with patch.dict(os.environ, {**grant, **change}, clear=True), self.assertRaises(ValueError):
                    allocation_hosts(b)
            for hosts in ("n1\n", "n1\nn1\n", "n1\nn2\nn3\n"):
                control.return_value.stdout = hosts
                with patch.dict(os.environ, grant, clear=True), self.assertRaises(ValueError):
                    allocation_hosts(b)

    def test_internal_limits(self):
        from lib.slurm_memory import limits, check_grant
        b = budget("--slurm --memory-mode internal --memory-gb-per-node 4 --nodes 2")
        self.assertNotIn("--mem=", " ".join(b.batch_command("/work", True)))
        with self.assertRaises(ValueError):
            budget("--slurm", slurm={"memory_mode": "guess"})
        with patch("lib.slurm_memory._show", return_value="MinMemoryCPU=512M"):
            self.assertEqual(check_grant(b, ["a","b"], [8,12], {"SLURM_JOB_ID":"3"}), 4096)
            with self.assertRaises(ValueError):
                check_grant(b, ["a","b"], [7,12], {"SLURM_JOB_ID":"3"})
        with patch("lib.slurm_memory._show", return_value="AllocTRES=mem=100G"), self.assertRaises(ValueError):
            check_grant(b, ["a","b"], [8,12], {"SLURM_JOB_ID":"3"})
        with patch("lib.slurm_memory._show", side_effect=["RealMemory=8192", "RealMemory=2048"]), self.assertRaises(ValueError):
            check_grant(b, ["a","b"], [8,12], {"SLURM_MEM_PER_NODE":"0"})
        with tempfile.TemporaryDirectory() as path:
            root = Path(path)
            proc = root / "cgroup"
            proc.write_text("0::/job_1/step_2\n")
            step = root / "job_1/step_2"
            step.mkdir(parents=True)
            (step / "memory.max").write_text(str(128*1024**2))
            (step.parent / "memory.max").write_text(str(4096*1024**2))
            self.assertEqual(list(limits(proc, root, True)), [4096])
            self.assertEqual(min(limits(proc, root)), 128)

    def test_worker_r_scratch_with_spaces(self):
        with tempfile.TemporaryDirectory() as work:
            scratch = Path(work) / "project with spaces"
            scratch.mkdir()
            fast = Path(work) / "local"
            fast.mkdir()
            env = dict(os.environ, TMPDIR=str(scratch), TMP=str(scratch), TEMP=str(scratch),
                       SLURM_TMPDIR=str(fast))
            result = subprocess.run(
                ["bash", ROOT / "scripts/pixi_run.sh", os.environ["PIXI_BIN"], ROOT / "pixi.toml",
                 "r", "Rscript", "--vanilla", "-e", 'cat(dirname(tempdir()))'],
                text=True, check=True, stdout=subprocess.PIPE, env=env)
            self.assertEqual(Path(result.stdout).resolve(), fast.resolve())

    def test_fragmentation_and_release(self):
        pool = Nodes(["n1", "n2"], 8, 1000)
        for request in ((0, 10), (9, 1), (1, 1001)):
            with self.assertRaises(ValueError), pool.reserve(*request):
                self.fail("impossible placement")
        waiting = Event()
        def pending():
            waiting.set()
            with pool.reserve(4, 500) as host:
                return host
        with ThreadPoolExecutor(max_workers=1) as executor, pool.reserve(7, 50) as first:
            with pool.reserve(1, 900) as second:
                self.assertNotEqual(first, second)
                # The cluster has 8 CPUs and 1050 MiB free, but no single node fits.
                future = executor.submit(pending)
                self.assertTrue(waiting.wait(5))
                self.assertFalse(future.done())
            self.assertEqual(future.result(5), second)
        self.assertEqual(pool.free, {"n1": (8, 1000), "n2": (8, 1000)})
        pool.cancel()
        with self.assertRaises(RuntimeError), pool.reserve(1, 1):
            self.fail("cancelled")


class Workflow(unittest.TestCase):
    def setUp(self):
        fixture = self.fixture = orchestration_smoke.Workflow("test_complete_diamond_csi_and_resume")
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        self.project, self.env = fixture.project, fixture.env
        for key in list(self.env):
            if key.startswith(("SLURM_", "SBATCH_", "PLANT_")):
                self.env.pop(key)
        for tool in ("scontrol", "srun", "sbatch"):
            # Never fall through to the host scheduler if the archive lost +x.
            shim = fixture.bin / tool
            shutil.copyfile(ROOT / "validation/mock_slurm.py", shim)
            shim.chmod(0o700)
            self.assertEqual(shutil.which(tool, path=self.env["PATH"]), str(shim))
        self.env.update(TEST_SLURM_ROOT=str(fixture.base), TEST_NODE_CPU="4",
                        TEST_NODE_MEMORY="131072")
        # Keep four samples with real Snakemake and the existing instrumented tools.
        samples = self.project / "samples.tsv"
        lines = samples.read_text().splitlines()
        samples.write_text("\n".join(lines[i] for i in (0, 1, 2, 4, 5)) + "\n")
        comparisons = self.project / "contrasts.tsv"
        comparisons.write_text("\n".join(comparisons.read_text().splitlines()[:2]) + "\n")
        fixture.config["venn"].update(enabled=False, plots={})
        fixture.config.update(executor="slurm")
        fixture.config["slurm"].update(nodes=2, cpus_per_node=4, memory_gb_per_node=128, partition="lab")
        fixture.config["eggnog7"]["search_method"] = "mmseqs"
        self.history = fixture.base / "scheduler.jsonl"

    def allocations(self):
        return [json.loads(s) for s in self.history.read_text().splitlines()]

    def records(self):
        return sorted((self.project / "results/provenance").glob("*/manifest.json"))

    def test_dry_run_local_override_and_invalid_memory(self):
        dry = self.fixture.run_workflow("--dry-run", "--core-only", "--nodes", "2",
                                        "--cpus-per-node", "64", "--memory-gb-per-node", "256")
        for value in ("--cpus-per-task=64", "--mem=262144M", "--cores 128", "--max-threads 64"):
            self.assertIn(value, dry)
        self.assertFalse(self.history.exists())
        self.assertFalse(self.records())
        self.assertFalse((self.project / "results").exists())
        # A 128 GiB index does not fit on one 64 GiB host, even with two hosts.
        error = self.fixture.run_workflow("--core-only", "--dry-run", "--memory-gb-per-node", "64",
                                          success=False)
        self.assertIn("单节点内存上限", error)
        self.assertFalse(self.history.exists())
        self.fixture.run_workflow("--local", "--core-only", "--cores", "3", "--memory-gb", "128")
        self.assertFalse(self.history.exists())
        self.assertEqual(json.loads(self.records()[-1].read_text())["execution"]["executor"], "local")

    def test_site_managed_memory(self):
        self.env.update(TEST_INTERNAL="1", TEST_NODE_MEMORY="2048", SBATCH_MEM_PER_NODE="999",
                        SLURM_MEM_PER_CPU="2", SRUN_MEM_PER_GPU="3")
        self.fixture.config["slurm"].update(memory_mode="internal", memory_gb_per_node=2)
        res = self.fixture.config["resources"]
        for key in res:
            if key.endswith("_memory_mb"):
                res[key] = 1024
        res["sort_memory_per_thread_mb"] = 96
        self.fixture.run_workflow("--core-only", "--wait")
        self.assertTrue(any(a[0] == "srun" for a in self.allocations()))
        self.assertFalse(any(x.startswith("--mem") for a in self.allocations() for x in a))
        record = json.loads(self.records()[-1].read_text())
        self.assertEqual(record["execution"]["memory_mode"], "internal")
        self.env["TEST_NODE_MEMORY"] = "1024"
        self.assertIn("仅分配", self.fixture.run_workflow("--core-only", "--wait", success=False))

    def test_submit_spread_noop_and_partial(self):
        self.fixture.run_workflow("--wait", "--account", "dept", "--qos", "normal")
        calls = self.allocations()
        self.assertEqual([c[0] for c in calls].count("sbatch"), 1)
        for option in ("--partition=lab", "--account=dept", "--qos=normal", "--wait"):
            self.assertIn(option, calls[0])
        manifest = self.records()[-1]
        record = json.loads(manifest.read_text())
        self.assertEqual((record["status"], record["execution"]["job_id"]), ("success", "987"))
        self.assertEqual((record["cores"], record["memory_gb"]), (8, 256))
        steps = [json.loads(s) for s in (manifest.parent / "steps.jsonl").read_text().splitlines()]
        self.assertEqual({s["node"] for s in steps}, {"node01", "node02"})
        self.assertTrue(all(s["worker"] == s["node"] and s["returncode"] == 0 for s in steps))
        self.assertTrue(all(s["threads"] <= 4 and s["memory_mb"] <= 131072 for s in steps))
        mmseqs = next(s for s in steps if s["rule"] == "eggnog7_annotation")
        self.assertEqual((mmseqs["threads"], mmseqs["memory_mb"]), (4, 131072))
        self.assertEqual(sum(s["rule"] == "feature_counts" for s in steps), 1)
        self.assertEqual(sum(s["rule"] == "align_reads" for s in steps), 4)
        self.assertIn("Nothing to be done", self.fixture.run_workflow("--wait"))
        self.assertFalse((self.records()[-1].parent / "steps.jsonl").read_text())
        self.assertIn("Nothing to be done", self.fixture.run_workflow("--local", "--core-only"))
        self.env.update(SLURM_JOB_ID="987", SLURM_JOB_NODELIST="node[01-02]",
                        SLURM_JOB_CPUS_PER_NODE="4(x2)", SLURM_MEM_PER_NODE="131072")
        self.fixture.run_workflow("--orgdb-only", "eggnog7", "--force-all")
        self.assertEqual(sum(c[0] == "sbatch" for c in self.allocations()), 2)
        steps = (self.records()[-1].parent / "steps.jsonl").read_text().splitlines()
        self.assertEqual({json.loads(r)["rule"] for r in steps}, {"custom_orgdb", "plot_orgdb"})

    def test_invalid_submission_drift_and_visibility(self):
        for option in ("TEST_DENY_SUBMIT", "TEST_CONFIG_DRIFT"):
            self.env[option] = "1"
            self.fixture.run_workflow("--core-only", success=False)
            self.assertFalse(self.records())
            self.env.pop(option)
        self.env["TEST_HIDE_NODE"] = "node02"
        error = self.fixture.run_workflow("--wait", "--core-only", success=False)
        self.assertIn("共享目录检查失败", error)
        self.assertFalse((self.project / "results/aligned").exists())
        self.assertEqual(json.loads(self.records()[-1].read_text())["status"], "failed")

    def test_missing_worker_input_preserves_previous_results(self):
        self.fixture.run_workflow("--core-only", "--wait")
        bam = self.project / "results/aligned/LL-1-1.bam"
        original = bam.read_bytes(), bam.stat().st_mtime_ns
        self.env["TEST_MISSING_INPUT"] = "node02"
        error = self.fixture.run_workflow("--core-only", "--wait", "--force-all", success=False)
        self.assertIn("node02 无法读取流程输入", error)
        self.assertIn("invisible-read.fq.gz", error)
        self.assertEqual((bam.read_bytes(), bam.stat().st_mtime_ns), original)
        self.assertFalse((self.records()[-1].parent / "steps.jsonl").read_text())

    def test_failure_and_restart(self):
        self.env["TEST_FAIL_RULE"] = "feature_counts"
        self.fixture.run_workflow("--wait", "--core-only", success=False)
        failed = self.records()[-1]
        self.assertEqual(json.loads(failed.read_text())["status"], "failed")
        steps = [json.loads(s) for s in (failed.parent / "steps.jsonl").read_text().splitlines()]
        self.assertIn(("feature_counts", 17), [(s["rule"], s["returncode"]) for s in steps])
        self.assertFalse((self.project / "results/de/de_results.tsv").exists())
        self.env.pop("TEST_FAIL_RULE")
        self.env["TEST_RETRY_RULE"] = "feature_counts"
        self.fixture.run_workflow("--wait", "--core-only", "--retries", "1")
        rerun = self.records()[-1]
        self.assertEqual(json.loads(rerun.read_text())["status"], "success")
        rules = {json.loads(line)["rule"] for line in (rerun.parent / "steps.jsonl").read_text().splitlines()}
        self.assertIn("feature_counts", rules)
        self.assertNotIn("align_reads", rules)
        steps = [json.loads(row) for row in (rerun.parent / "steps.jsonl").read_text().splitlines()]
        self.assertEqual([(step["attempt"], step["returncode"]) for step in steps
                          if step["rule"] == "feature_counts"], [(1, 72), (2, 0)])


if __name__ == "__main__":
    unittest.main(verbosity=2)
