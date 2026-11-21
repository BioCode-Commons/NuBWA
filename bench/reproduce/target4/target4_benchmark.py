#!/usr/bin/env python3
"""Compare the checkpoint-only GRCh38 benchmark with original stock BWA-MEM2."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
from statistics import median
import subprocess
import sys

from target4_scope import (
    FILE_CAP, GIB, METHOD, RESERVATION, canonical_sources, file_id, scoped_source, sha256,
)


HERE = Path(__file__).resolve().parent
PROFILE = HERE / "target4_benchmark.json"
MONITOR = HERE / "target4_monitor.py"
SCOPE = HERE / "target4_scope.py"
COMPILE_LOCK = "tmp/post-fr5/compile.lock"
LIGHT_LOCK = "tmp/target4/light-timing.lock"
HEAVY_LOCK = "tmp/heavy.lock"
CANDIDATE_MARKERS = (
    "stride=8 io=mmap workers=8", "[REPEAT-PREFIX-MAP] storage=mmap",
    "[CROSS-WITNESS] binding=verified", "[REF0123] storage=mmap",
)
DIAGNOSTIC_MARKERS = ("[CP-THP]", "[FIRST-BWT]")
PROFILE_PHASES = {
    "smem": "SMEM compute avg",
    "suffix_and_chain": "SAL compute avg",
    "banded_extension": "BSW time, avg",
    "sam": "--WORKER_SAM avg",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text())


def dump(value):
    return json.dumps(value, indent=2) + "\n"


def write_json(path, value):
    with path.open("x") as stream:
        stream.write(dump(value))


def file(path, executable=False):
    require(path.is_file() and os.access(path, os.R_OK), f"Missing or unreadable input: {path}")
    require(not executable or os.access(path, os.X_OK), f"Input is not executable: {path}")
    return path


def subject(path, commit, digest):
    executable = file(path.resolve(), executable=True)
    with executable.open("rb") as stream:
        require(stream.read(4) == b"\x7fELF", f"Expected a native mapper ELF: {executable}")
    require(sha256(executable) == digest, f"Executable SHA-256 mismatch: {executable}")
    with executable.open("rb") as stream:
        md5 = hashlib.file_digest(stream, "md5").hexdigest()
    return dict(actual_binary=str(executable), actual_binary_sha256=digest, actual_binary_md5=md5,
                actual_source={"git_commit": commit}, git_commit=commit)


def candidate(path, manifest_path, historical_digest):
    manifest = file(manifest_path.resolve())
    manifest_bytes = manifest.read_bytes()
    source = json.loads(manifest_bytes)
    hashes = {source[key] for key in ("binary_sha256", "actual_binary_sha256") if key in source}
    require(len(hashes) == 1, "Candidate manifest must bind one executable SHA-256")
    digest = hashes.pop()
    commit = source.get("git_commit", "")
    require(isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest),
            "Candidate manifest requires a lowercase hexadecimal SHA-256")
    require(isinstance(commit, str) and re.fullmatch(r"[0-9a-f]{40}", commit),
            "Candidate manifest requires a full git_commit")
    result = subject(path, commit, digest)
    result["actual_source"].update(
        manifest=str(manifest), manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(),
    )
    result["matches_historical_candidate"] = digest == historical_digest
    return result


def cpu_set(spec):
    cpus = set()
    for part in spec.split(","):
        ends = [int(value) for value in part.split("-")]
        cpus.update(range(ends[0], ends[-1] + 1))
    return cpus


def validate_golden(path, argv, size, file_identity):
    wanted = b"\tCL:" + os.fsencode(" ".join(argv)) + b"\n"
    with file(path).open("rb") as stream:
        identity = file_id(os.fstat(stream.fileno()))
        require(identity[2] == size and identity == tuple(file_identity),
                f"Stock SAM differs from the recorded oracle: {path}")
        for line in stream:
            if line.startswith(b"@PG\t") and line.endswith(wanted):
                require(identity == file_id(path.stat()), f"Stock SAM changed during preflight: {path}")
                return identity
            if not line.startswith(b"@"):
                break
    raise ValueError(f"Stock SAM @PG command line does not match this workload: {path}")


def plan_workload(root, stock_argv0, reference, config, raw):
    inputs = [file(root / p) for p in config["reads"]]
    argv = [stock_argv0, "mem", "-t", str(config["threads"]), *config["extra"],
            str(reference), *map(str, inputs)]
    golden = root / config["golden"]
    identity = validate_golden(golden, argv, config["golden_bytes"], config["golden_file_id"])
    storage = config["compare"]
    scoped_source(raw, storage)
    cpus = cpu_set(config["cpu"])
    require(len(cpus) == config["threads"] and cpus <= os.sched_getaffinity(0),
            f"Required CPUs unavailable: {config['cpu']}")
    return config | dict(argv=argv, golden=str(golden), oracle_id=identity, cpu_ids=sorted(cpus),
                         file_limit_bytes=FILE_CAP[storage], disk_reservation_bytes=RESERVATION[storage])


def plan(args, root, output):
    config = read_json(PROFILE)
    raw = canonical_sources(root, config["canonical_sha256"])
    for lock in (COMPILE_LOCK, LIGHT_LOCK, HEAVY_LOCK):
        file(root / lock)
    stock_config = config["stock"]
    stock_path = root / stock_config["path"]
    stock = subject(stock_path, stock_config["git_commit"], stock_config["sha256"])
    native = candidate(args.candidate, args.candidate_manifest, config["historical_candidate_sha256"])
    require(native["actual_binary_sha256"] != stock["actual_binary_sha256"], "Candidate ELF equals stock")
    reference = file(root / config["reference"])
    for suffix in (".0123", ".amb", ".ann", ".bwt.2bit.64"):
        file(Path(str(reference) + suffix))
    native_env = config["candidate_env"] | {
        key: str(file(root / value)) for key, value in config["candidate_paths"].items()
    }
    order = [
        ("forward-stock", "l16", "stock"), ("forward-candidate", "l16", "candidate"),
        ("reverse-candidate", "l16", "candidate"), ("reverse-stock", "l16", "stock"),
    ]
    if args.suite == "matrix":
        order.extend([("l32-candidate", "l32", "candidate"), ("c20-candidate", "c20", "candidate")])
    workloads = {
        name: plan_workload(root, str(stock_path), reference, config["workloads"][name], raw)
        for name in dict.fromkeys(name for _, name, _ in order)
    }
    arms = [dict(label=label, workload=name, role=role, output=str(output / label))
            for label, name, role in order]
    return dict(workspace=str(root), output=str(output), suite=args.suite, canonical_sha256=config["canonical_sha256"],
                monitor_sha256=sha256(MONITOR), stock=stock, candidate=native, candidate_env=native_env,
                address_space_limit_bytes=40 * GIB, mem_available_floor_bytes=30 * GIB,
                workspace_limit_bytes=150 * GIB, workloads=workloads, arms=arms)


def phase_seconds(metrics):
    profile = metrics["profile_values"]
    phases = {"index": metrics["index_load_seconds"]}
    phases.update({name: profile.get(key) for name, key in PROFILE_PHASES.items()})
    require(all(isinstance(value, (int, float)) and math.isfinite(value) and value > 0
                for value in phases.values()), "Missing or invalid timing profile")
    phases["remaining_wall"] = metrics["wall_seconds"] - sum(phases.values())
    return phases


def run_arm(arm, campaign):
    root = Path(campaign["workspace"])
    output = Path(arm["output"])
    output.mkdir()
    work = campaign["workloads"][arm["workload"]]
    runner = output / "runner"
    shutil.copyfile(MONITOR, runner)
    runner.chmod(0o755)
    require(sha256(runner) == campaign["monitor_sha256"], "Monitor changed since preflight")
    subject = campaign[arm["role"]]
    meta = subject | dict(argv0=work["argv"][0], heavy_lock_path=str(root / HEAVY_LOCK),
                          monitor_interval_seconds=0.05)
    write_json(runner.with_suffix(".source.json"), meta)
    overrides = campaign["candidate_env"] if arm["role"] == "candidate" else {}
    env = {key: value for key, value in os.environ.items()
           if not key.startswith(("BWAOPT_", "BWA_IO_", "BWA_CPU_SAMPLE_", "LD_", "PYTHON", "MALLOC_"))
           and key not in ("GLIBC_TUNABLES", "MEMCAP", "GCONV_PATH")}
    env.update(PATH="/usr/bin:/bin", MEMCAP="40G", BWAOPT_CAP="rlimit", BWAOPT_SAM_COMPARISON="complete",
               BWAOPT_GOLDEN=work["golden"], PYTHONDONTWRITEBYTECODE="1", **overrides)
    invocation = output / "invocation.json"
    command = ["/usr/bin/flock", str(root / COMPILE_LOCK), "/usr/bin/flock", str(root / LIGHT_LOCK),
               sys.executable, "-B", str(SCOPE), str(invocation)]
    oracle_sha256 = work.get("golden_sha256") if arm["label"] == "forward-stock" else None
    write_json(invocation, dict(
        workspace=str(root), storage=work["compare"], golden=work["golden"], oracle_id=work["oracle_id"],
        oracle_sha256=oracle_sha256,
        canonical_sha256=campaign["canonical_sha256"], launcher=command, overrides=overrides,
        runner_args=[str(runner), work["set"], str(work["threads"]), work["cpu"], str(output), *work["extra"]],
    ))
    with (output / "launcher.log").open("xb") as log:
        rc = subprocess.run(command, cwd=root, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    require(rc == 0, f"{arm['label']} failed with status {rc}. See {output / 'launcher.log'}")

    metrics = read_json(output / "metrics.json")
    identity = read_json(output / "identity.json")
    observed = read_json(output / "memory-summary.json")
    require(metrics["sam_comparison"] == "complete" and metrics["source"] == meta
            and identity["identical"] == "yes" and identity["method"] == METHOD
            and identity["golden"] == metrics["golden"] == work["golden"]
            and metrics["exit_code"] == identity["exit_code"] == observed["exit_code"] == 0
            and observed["actual_binary_sha256"] == subject["actual_binary_sha256"]
            and observed["argv"] == metrics["bwa_argv"] == work["argv"],
            f"Complete SAM or executable provenance check failed: {output}")
    require(file_id(Path(work["golden"]).stat()) == tuple(work["oracle_id"]),
            f"Stock SAM changed during comparison: {work['golden']}")
    peak_vas = observed["maximum_bytes"].get("VmPeak", 0)
    peak_rss = observed["maximum_bytes"].get("VmHWM", 0)
    as_cap = campaign["address_space_limit_bytes"]
    file_cap = work["file_limit_bytes"]
    require(observed["launch_affinity"] == work["cpu_ids"] and observed["launch_rlimit_as"] == [as_cap] * 2
            and observed["launch_rlimit_fsize"] == [file_cap] * 2 and observed["launch_rlimit_core"] == [0, 0]
            and metrics["mem_available_start_bytes"] >= campaign["mem_available_floor_bytes"]
            and 0 < peak_vas <= as_cap and peak_rss > 0,
            f"Observed resource configuration check failed: {output}")
    stderr = (output / "bwa.stderr.log").read_text(errors="replace")
    chunks = re.findall(r"^\[0000\] read_chunk: \d+, work_chunk_size: \d+, nseq: (\d+)$", stderr, re.M)
    batch_reads = [int(count) for count in chunks if int(count)]
    reads = sum(batch_reads)
    require(batch_reads == work["batch_reads"] and reads == work["pairs"] * 2,
            f"Observed default-K partitions differ: {output}")
    markers_ok = (all(marker in stderr for marker in CANDIDATE_MARKERS) if arm["role"] == "candidate"
                  else not any(marker in stderr for marker in CANDIDATE_MARKERS))
    require(markers_ok and not any(marker in stderr for marker in DIAGNOSTIC_MARKERS),
            f"Unexpected mapper route or diagnostic output: {output}")
    wall = metrics["wall_seconds"]
    require(isinstance(wall, (int, float)) and math.isfinite(wall) and wall > 0,
            f"Missing or invalid external elapsed time: {output}")
    phases = phase_seconds(metrics)
    sam = output / "out.sam"
    if work["compare"] == "stream":
        require(not sam.exists() and identity["storage"] == "pipe" and identity["stock_file_stable"]
                and identity["complete_bytes"] == work["golden_bytes"],
                f"Stream comparison receipt is incomplete: {output}")
    else:
        require(sam.stat().st_size == work["golden_bytes"], f"Compared SAM extent differs: {output}")
        sam.unlink()
    receipt = arm | dict(
        argv=observed["argv"], actual_binary_sha256=observed["actual_binary_sha256"],
        complete_sam_bytes=work["golden_bytes"], stock_oracle_sha256_checked=oracle_sha256,
        reads=reads, batch_reads=batch_reads, storage=work["compare"],
        purpose=work["purpose"], wall_seconds=wall, phase_seconds=phases,
        user_seconds=metrics["user_seconds"],
        sys_seconds=metrics["sys_seconds"], max_rss_gib=metrics["max_rss_gib"],
        sampled_peak_rss_bytes=peak_rss, sampled_peak_vas_bytes=peak_vas,
    )
    write_json(output / "accepted.json", receipt)
    print(f"{arm['label']}  {wall:.2f} s  {work['golden_bytes']:,} identical SAM bytes", flush=True)
    return receipt


def execute(output, campaign):
    # Atomic creation rejects reruns and concurrent reuse of the same output root.
    output.mkdir()
    write_json(output / "plan.json", campaign)
    results = [run_arm(arm, campaign) for arm in campaign["arms"]]
    comparisons = []
    for order, stock, native in (("stock-first", results[0], results[1]),
                                 ("candidate-first", results[3], results[2])):
        a, b = stock["wall_seconds"], native["wall_seconds"]
        comparisons.append(dict(order=order, stock_wall_seconds=a, candidate_wall_seconds=b, speedup=a / b))
    medians = {}
    for role in ("stock", "candidate"):
        paired = [row for row in results[:4] if row["role"] == role]
        medians[role] = {phase: median(row["phase_seconds"][phase] for row in paired)
                         for phase in paired[0]["phase_seconds"]}
        medians[role]["wall"] = median(row["wall_seconds"] for row in paired)
    summary = dict(paired_timing=comparisons, median_paired_speedup=median(row["speedup"] for row in comparisons),
                   medians_seconds=medians, candidate=campaign["candidate"], arms=results)
    write_json(output / "summary.json", summary)
    print(f"L/16 median paired speedup  {summary['median_paired_speedup']:.6f}x", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path, help="Root of the canonical benchmark workspace")
    parser.add_argument("--candidate", required=True, type=Path, help="Candidate AVX512BW executable")
    parser.add_argument("--candidate-manifest", required=True, type=Path, help="JSON binding ELF SHA-256 and source commit")
    parser.add_argument("--output", type=Path, help="Fresh campaign directory under workspace/tmp")
    parser.add_argument("--suite", choices=("l16", "matrix"), default="l16",
                        help="Add the established L/32 and streaming chr20 qualifications with matrix")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true", help="Check prerequisites and print the plan (default)")
    mode.add_argument("--execute", action="store_true", help="Run the specified campaign")
    args = parser.parse_args()
    root = args.workspace.resolve()
    output = (args.output or root / "tmp/target4-benchmark").resolve()
    tmp = root / "tmp"
    require(output != tmp and output.is_relative_to(tmp), f"Output must be under {tmp}")
    require(output.parent.is_dir() and not output.exists(), f"Fresh output directory required: {output}")
    campaign = plan(args, root, output)
    if args.execute:
        execute(output, campaign)
    else:
        print(dump(campaign | {"mapper_executions": 0}), end="")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError) as error:
        sys.exit(str(error))
