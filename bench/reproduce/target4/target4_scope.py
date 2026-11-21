"""Apply the bounded SAM storage profile to the canonical workspace runner."""

import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys


GIB = 1024**3
MIB = 1024**2
METHOD = "cmp (complete SAM bytes including header)"
FILE_CAP = {"file": 4 * GIB, "stream": 64 * MIB}
RESERVATION = {"file": 4 * GIB + 128 * MIB, "stream": 128 * MIB}


def file_id(st):
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def canonical_sources(workspace, expected):
    for name, digest in expected.items():
        if sha256(workspace / name) != digest:
            raise ValueError(f"Canonical benchmark dependency changed: {workspace / name}")
    return workspace / "bench/run_bwa.py"


def verify_oracle(golden, oracle_id, digest):
    with golden.open("rb") as stock:
        if file_id(os.fstat(stock.fileno())) != tuple(oracle_id):
            raise ValueError(f"Stock SAM differs from the recorded oracle: {golden}")
        if digest and hashlib.file_digest(stock, "sha256").hexdigest() != digest:
            raise ValueError(f"Stock SAM SHA-256 mismatch: {golden}")
        if file_id(os.fstat(stock.fileno())) != tuple(oracle_id) or file_id(golden.stat()) != tuple(oracle_id):
            raise ValueError(f"Stock SAM changed during verification: {golden}")


def cmp_stream(popen, command, cpus, golden, stderr, oracle_id):
    """Compare the raw SAM pipe to the opened oracle and reap both children."""
    with golden.open("rb") as stock:
        fd = stock.fileno()
        if file_id(os.fstat(fd)) != tuple(oracle_id):
            raise ValueError(f"Stock SAM changed before streaming: {golden}")
        mapper = popen(command, cpus, stdout=subprocess.PIPE, stderr=stderr, start_new_session=True)
        comparator = None
        try:
            comparator = popen(
                ["/usr/bin/cmp", "--", f"/proc/self/fd/{fd}", "-"], cpus,
                stdin=mapper.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, pass_fds=(fd,),
            )
            mapper.stdout.close()
            stdout, cmp_stderr = comparator.communicate(timeout=900)
            cmp_code = comparator.returncode
            # Once cmp closes the read end, allow the mapper to report its write failure.
            try:
                mapper_code = mapper.wait(timeout=60 if cmp_code == 0 else 12)
            except subprocess.TimeoutExpired:
                if cmp_code == 0:
                    raise
                os.killpg(mapper.pid, signal.SIGKILL)
                mapper_code = mapper.wait()
        finally:
            try:
                if not mapper.stdout.closed:
                    mapper.stdout.close()
            finally:
                try:
                    if comparator is not None and comparator.poll() is None:
                        try:
                            comparator.kill()
                        except ProcessLookupError:
                            pass
                        finally:
                            comparator.communicate(timeout=12)
                finally:
                    try:
                        if mapper.poll() is None:
                            os.killpg(mapper.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    finally:
                        mapper.wait()
        stable = tuple(oracle_id) == file_id(os.fstat(fd)) == file_id(golden.stat())
        status = cmp_code or mapper_code or (0 if stable else 2)
        return mapper_code, dict(
            identical="no" if status else "yes", method=METHOD, golden=str(golden),
            exit_code=status, stdout=stdout.decode(errors="replace"),
            stderr=cmp_stderr.decode(errors="replace"), storage="pipe",
            mapper_status=mapper_code, comparator_status=cmp_code, stock_file_stable=stable,
            complete_bytes=oracle_id[2] if status == 0 else None,
        )


def replace_once(source, original, replacement):
    if source.count(original) != 1:
        raise ValueError(f"Canonical runner anchor changed: {original.splitlines()[0]}")
    return source.replace(original, replacement, 1)


def scoped_source(path, storage):
    # The shared runner currently hardcodes reservations and regular-file output.
    # Keep its parser, affinity, locked preflight, execution and timing metrics.
    source = replace_once(
        path.read_text(),
        "disk_check(32*GIB if a.set == 'c20' else 12*GIB if a.set == 'L' else 4*GIB)",
        "disk_check(disk_reservation)",
    )
    if storage == "stream":
        source = replace_once(
            source,
            """        with (Path('/dev/null') if os.environ.get('BWAOPT_SINK_NULL') == '1' else out / 'out.sam').open('wb') as sam, (out / 'bwa.stderr.log').open('wb') as err:
            metrics['host_loadavg_start'] = list(os.getloadavg())
            metrics['alignment_started_utc'] = datetime.now(timezone.utc).isoformat()
            rc = run_capped(timed, a.cpulist, stdout=sam, stderr=err).returncode
            metrics['alignment_finished_utc'] = datetime.now(timezone.utc).isoformat()""",
            """        with (out / 'bwa.stderr.log').open('xb') as err:
            metrics['host_loadavg_start'] = list(os.getloadavg())
            metrics['alignment_started_utc'] = datetime.now(timezone.utc).isoformat()
            rc, stream_identity = compare_stream(popen_capped, timed, a.cpulist, inside(golden), err, oracle_id)
            metrics['alignment_finished_utc'] = datetime.now(timezone.utc).isoformat()""",
        )
        source = replace_once(
            source,
            """        if golden:
            gate = complete_sam_gate if sam_comparison == 'complete' else strict_gate
            gate(golden, out/'out.sam', out/'identity.json')""",
            """        (out/'identity.json').write_text(json.dumps(stream_identity, indent=2)+'\\n')
        if stream_identity['identical'] != 'yes':
            raise RuntimeError(f'Complete streamed SAM comparison failed; see {out / "identity.json"}')""",
        )
    else:
        source = replace_once(
            source,
            "            gate(golden, out/'out.sam', out/'identity.json')",
            "            gate(golden, out/'out.sam', out/'identity.json')\n"
            "            verify_bound_oracle(inside(golden), oracle_id, oracle_sha256)",
        )
    return compile(source, str(path), "exec")


def main(invocation):
    plan = json.loads(Path(invocation).read_text())
    root = Path(plan["workspace"])
    raw = canonical_sources(root, plan["canonical_sha256"])
    storage = plan["storage"]
    for key in ("TMPDIR", "TMP", "TEMP"):
        os.environ[key] = str(root / "tmp")
    os.environ["GIT_OPTIONAL_LOCKS"] = "0"
    if os.environ.get("BWAOPT_SAM_COMPARISON") != "complete" or os.environ.get("BWAOPT_GOLDEN") != plan["golden"]:
        raise ValueError("Scoped runner requires the planned raw stock SAM")
    if file_id(Path(plan["golden"]).stat()) != tuple(plan["oracle_id"]):
        raise ValueError("Stock SAM changed since preflight")
    resource.setrlimit(resource.RLIMIT_FSIZE, (FILE_CAP[storage],) * 2)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    sys.argv = [str(raw), *plan["runner_args"]]
    sys.path.insert(0, str(raw.parent))
    # The canonical main acquires heavy.lock and performs the memory/cap probes.
    exec(scoped_source(raw, storage), {
        "__name__": "__main__", "__file__": str(raw),
        "disk_reservation": RESERVATION[storage], "compare_stream": cmp_stream,
        "oracle_id": plan["oracle_id"], "oracle_sha256": plan["oracle_sha256"],
        "verify_bound_oracle": verify_oracle,
    })


if __name__ == "__main__":
    main(sys.argv[1])
