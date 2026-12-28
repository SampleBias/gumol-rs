#!/usr/bin/env python3
"""Run and verify private, versioned Phase 5 engineering segments on a local filesystem."""
import argparse
import contextlib
import csv
import datetime
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import shutil
import signal
import struct
import stat
import subprocess
import sys
import tempfile
import time

from phase2 import load_json, sha

PROFILE = "phase5-engineering-1fs-v1"
NVT_2FS_PROFILE = "phase5-engineering-nvt-2fs-v1"
TIMESTEP_FS = {PROFILE: 1, NVT_2FS_PROFILE: 2}
DEFAULT_MATRIX = Path(__file__).resolve().parents[1]/"docs/study-readiness/study-matrix-v0.1.csv"
ROLES = {"study": "study.toml", "matrix": "matrix.csv", "topology": "system.prmtop", "coordinates": "system.inpcrd",
         "selections": "selections"}
STATIC = {"spec.json", "control.json", "cell.json", "worker", *ROLES.values()}
OUTPUT = {"samples.jsonl", "segment.trr", "checkpoint.json", "native.json", "stderr.log"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return load_json(path.read_text())


def sync_dir(path):
    with contextlib.ExitStack() as stack:
        fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
        stack.callback(os.close, fd)
        os.fsync(fd)


def publish(path, value):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(canonical(value))
            stream.flush()
            os.fsync(stream.fileno())
            os.replace(temporary, path)
            sync_dir(path.parent)
        finally:
            temporary.unlink(missing_ok=True)


def snapshot(src, dst, pin):
    with src.open("rb") as source, dst.open("xb") as out:
        require(stat.S_ISREG(os.fstat(source.fileno()).st_mode), "expected regular input")
        shutil.copyfileobj(source, out, length=1024*1024)
        out.flush()
        os.fchmod(out.fileno(), 0o500 if dst.name == "worker" else 0o400)
        os.fsync(out.fileno())
    require(sha(dst) == pin, f"snapshot checksum mismatch for {dst.name}")


def timestamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def host():
    cpu = next((s.split(":", 1)[1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
                if s.startswith("model name")), platform.machine())
    return {"system": platform.system(), "machine": platform.machine(), "kernel": platform.release(),
            "cpu": cpu, "rayon_threads": 1, "ld_library_path": os.environ.get("LD_LIBRARY_PATH", ""),
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES")}


def integer(value, low, high):
    return type(value) is int and low <= value <= high


def bound_origin(spec):
    binding = spec["origin"]
    require(set(binding) == {"record", "sha256"} and isinstance(binding["record"], str)
            and digest(binding["record"].encode("utf-8")) == binding["sha256"], "origin record digest differs")
    origin = load_json(binding["record"])
    require(origin["kind"] in ("phase6-equilibration-release-v1", "phase6-synthetic-origin-v1")
            and origin["accepted"] is True, "expected an accepted origin record")
    cell = origin["cell"]
    require(set(cell) == {"protein", "construct", "temperature_K", "replicate"}
            and type(cell["replicate"]) is int and cell["replicate"] == spec["replicate_seed"]
            and f'{cell["protein"]}_{cell["construct"]}' == spec["protein"]
            and cell["temperature_K"] == f'{spec["temperature_k"]:.2f}'
            and float(cell["temperature_K"]) == spec["temperature_k"], "origin cell differs from specification")
    for role in ("coordinates", "topology"):
        require(origin[role + "_sha256"] == spec["inputs"][role]["sha256"], f"origin {role} digest differs")
    if "model_start" in origin:
        require(type(origin["model_start"]) is int and origin["model_start"] in (41001, 41002),
                "unknown origin model start")
    require(("model_start" in origin) == (cell["protein"] == "CXCR4"), "origin model start differs from family")
    return origin


def check_spec(spec):
    keys = {"version", "purpose", "profile", "stage", "protein", "condition", "replicate_seed", "temperature_k",
            "ensemble", "backend", "frame_every", "total_steps", "wall_seconds", "address_space_mib",
            "file_limit_mib", "inputs", "worker_sha256"}
    if spec.get("version") == 3:
        keys.add("origin")
    if spec.get("version") == 2 or (spec.get("version") == 3 and "target_host" in spec):
        keys.add("target_host")
        require(spec.get("target_host") in ("rtx-pro-6000", "a100", "h100", "l4")
                and spec.get("backend") == "strict-gpu",
                "target host requires a supported strict-GPU profile")
    if "rayon_threads" in spec:
        keys.add("rayon_threads")
        require(integer(spec["rayon_threads"], 1, 1024), "invalid rayon_threads count")
    require(set(spec) == keys and type(spec["version"]) is int and spec["version"] in (1, 2, 3)
            and spec["purpose"] == "engineering" and spec["profile"] in TIMESTEP_FS, "unsupported attempt specification")
    require(spec["stage"] in ("pilot", "screen"), "unknown source matrix stage")
    require(spec["ensemble"] in ("nvt", "npt") and spec["backend"] in ("cpu", "strict-gpu"), "unsupported controls or backend")
    require(spec["profile"] != NVT_2FS_PROFILE or spec["ensemble"] == "nvt", "the 2 fs profile requires fixed-cell NVT")
    require(integer(spec["total_steps"], 1, 2**31-1) and integer(spec["frame_every"], 1, spec["total_steps"])
            and spec["total_steps"] % spec["frame_every"] == 0, "invalid step or output schedule")
    require(isinstance(spec["temperature_k"], (float, int)) and type(spec["temperature_k"]) is not bool
            and math.isfinite(spec["temperature_k"]) and spec["temperature_k"] > 0, "invalid engineering temperature")
    require(integer(spec["replicate_seed"], 0, 2**64-1)
            and all(integer(spec[k], 1, 2**31-1) for k in ("wall_seconds", "address_space_mib", "file_limit_mib")),
            "invalid seed or resource limit")
    require(set(spec["inputs"]) == set(ROLES), "missing or unknown source role")
    pins = [spec["worker_sha256"]]
    for ref in spec["inputs"].values():
        require(set(ref) == {"path", "sha256"} and isinstance(ref["path"], str) and ref["path"], "invalid input reference")
        pins.append(ref["sha256"])
    require(all(isinstance(p, str) and len(p) == 64 and set(p) <= set("0123456789abcdef") for p in pins), "invalid SHA-256 pin")
    if "origin" in spec:
        bound_origin(spec)


def matrix(worker, manifest, table):
    result = subprocess.run([worker, "matrix", manifest], capture_output=True, check=True)
    native = load_json(result.stdout.decode())
    require(native["schema_version"] == 1 and native["cells"], "empty or unknown study matrix")
    cells = {(r["protein"], f'{r["temperature_k"]:.2f}', r["replicate_seed"]):r for r in native["cells"]}
    assigned, screen, seen, rows = set(), set(), set(), []
    study_hash, table_hash = sha(manifest), sha(table)
    with table.open(newline="") as stream:
        reader = csv.DictReader(stream)
        columns = ["stage","protein","construct","role","temperature_K","replicate","velocity_seed",
                   "velocity_counter","thermostat_seed","thermostat_counter","duration_ns"]
        require(reader.fieldnames == columns, "unsupported Phase 1 matrix columns")
        for entry in reader:
            stage = entry["stage"]
            key = (entry["protein"]+"_"+entry["construct"], entry["temperature_K"], int(entry["replicate"]))
            require(stage in ("pilot","screen") and key in cells and (stage,key) not in seen,
                    "duplicate or unmatched planning row")
            seen.add((stage,key))
            if stage == "screen":
                screen.add(key)
            duration = float(entry["duration_ns"])
            require(math.isfinite(duration) and duration > 0 and (stage != "screen" or
                    duration*1e6 == cells[key]["screen_fs"]), "planned duration differs")
            identity = [stage,entry["protein"],entry["construct"],entry["temperature_K"],entry["replicate"]]
            row = dict(cells[key], stage=stage, role=entry["role"], planned_duration_ns=duration,
                       run_id=digest(canonical([study_hash,table_hash,*identity])))
            for role in ("velocity", "thermostat"):
                counter = 0
                while True:
                    encoded = "|".join(["gumol-sod3-cxcr4-v0.1", *identity, role, str(counter)]).encode("ascii")
                    seed = 1+int.from_bytes(hashlib.sha256(encoded).digest(), "big") % 2147483646
                    if seed not in assigned:
                        break
                    counter += 1
                require(entry[role+"_seed"] == str(seed) and entry[role+"_counter"] == str(counter),
                        "seed differs from the Phase 1 allocation")
                assigned.add(seed)
                row[role+"_seed"] = seed
            rows.append(row)
    require(screen == set(cells), "planning table does not cover the screen matrix")
    for row in rows:
        seed = int.from_bytes(hashlib.sha256(canonical([row["run_id"], "engineering-barostat"])).digest()[:8], "big")
        require(seed not in assigned, "engineering barostat seed collision")
        assigned.add(seed)
        row["barostat_seed"] = seed
    return rows


def controls(spec, row, spec_hash):
    cell = {"schema_version": 1, "source_cell": row, "engineering_spec_sha256": spec_hash}
    config = {k: spec[k] for k in ("profile", "backend", "ensemble", "temperature_k", "frame_every")}
    if "target_host" in spec:
        config["target_host"] = spec["target_host"]
    config.update({k: row[k] for k in ("run_id", "velocity_seed", "thermostat_seed", "barostat_seed")})
    config.update(cell_sha256=digest(canonical(cell)), inputs={
        **{r: spec["inputs"][r]["sha256"] for r in ("topology", "coordinates", "selections")},
        "worker": spec["worker_sha256"]})
    return cell, config


def select(worker, manifest, table, spec):
    rows = [r for r in matrix(worker, manifest, table) if all(r[k] == spec[k] for k in ("stage", "protein", "condition", "replicate_seed"))]
    require(len(rows) == 1, "selected cell absent or ambiguous")
    if "origin" in spec:
        cell = bound_origin(spec)["cell"]
        identity = [spec["stage"], cell["protein"], cell["construct"], cell["temperature_K"], str(cell["replicate"])]
        require(rows[0]["run_id"] == digest(canonical([sha(manifest), sha(table), *identity])),
                "origin differs from selected matrix row")
    return rows[0]


def identity(path):
    require(stat.S_ISREG(path.lstat().st_mode), f"unexpected artifact type: {path.name}")
    return {"size": path.stat().st_size, "sha256": sha(path)}


def checkpoint_boundary(path, spec, native, end):
    envelope = read(path)
    tag = "constrained-nvt" if spec["ensemble"] == "nvt" else "experimental-molecular-npt"
    require(set(envelope) == {"version", "component", "sha256", "payload"} and envelope["version"] == 1
            and envelope["component"] == tag and envelope["sha256"] == digest(envelope["payload"].encode()),
            "checkpoint envelope differs")
    state = load_json(envelope["payload"])
    phase = state["phase"]
    vv = state["integrator"]
    if tag == "experimental-molecular-npt":
        phase_text = phase
        phase = load_json(phase_text)
        vv = load_json(vv)
        require(phase["input_bundle_sha256"] == native["bundle_sha256"]
                and int(state["barostat"]["steps"]) == end, "NPT checkpoint bundle or proposal clock differs")
        require(phase["structure_sha256"] == vv["structure_sha256"] == state["barostat"]["structure_sha256"],
                "NPT component structures differ")
        phase = phase["phase"]
    else:
        # The constrained cache contains the digest of Rust's compact, field-ordered
        # orthorhombic phase representation. Rebuild it using the expected control digest.
        compact_phase = json.dumps(phase, separators=(",", ":"))
        binding = hashlib.sha256(b"gumol-orthorhombic-phase-space-v1\0")
        for item in (native["bundle_sha256"], vv["structure_sha256"], compact_phase):
            raw = item.encode()
            binding.update(len(raw).to_bytes(8, "little"))
            binding.update(raw)
        bound = {"version":1, "input_bundle_sha256":native["bundle_sha256"],
                 "structure_sha256":vv["structure_sha256"], "phase":phase, "binding_sha256":binding.hexdigest()}
        phase_text = json.dumps(bound, separators=(",", ":"))
    require(digest(phase_text.encode()) == vv["phase_sha256"], "checkpoint cache or control binding differs")
    timestep = TIMESTEP_FS[spec["profile"]]
    require(vv["timestep_bits"] == struct.pack(">d", timestep).hex()
            and state["thermostat"]["tau_bits"] == struct.pack(">d", 100 / timestep).hex(),
            "checkpoint timestep or CSVR relaxation differs from profile")
    require(state["version"] == phase["version"] == vv["version"] == 1
            and phase["step"] == str(end) and phase["time_fs_bits"] == struct.pack(">d", end * timestep).hex()
            and phase["input_sha256"] == spec["inputs"]["topology"]["sha256"]
            and len(phase["position_bits"]) == len(phase["velocity_bits"]) == len(vv["acceleration_bits"]) == native["atoms"]
            and state["thermostat"]["version"] == 1, "checkpoint state or clock differs")


def check_outputs(root, spec, worker, start, end):
    native = read(root/"native.json")
    timestep = TIMESTEP_FS[spec["profile"]]
    require(native["schema_version"] == 1 and native["bundle_sha256"] == sha(root/"control.json")
            and native["start"] == start and native["end"] == end and native["time_fs"] == end * timestep
            and native.get("timestep_fs", 1) == timestep
            and integer(native["atoms"], 1, 2**31-1) and integer(native["constraints"], 1, 3*native["atoms"]),
            "invalid native segment receipt")
    if "target_host" in spec:
        device = native["device"]
        hardware = device["hardware"]
        expected_threads = spec.get("rayon_threads", 4)
        if spec["target_host"] == "rtx-pro-6000":
            require(device["rayon_threads"] == 4 and native["build"]["gpu"] is True
                    and "RTX PRO 6000 Blackwell" in hardware["model"] and hardware["memory_MiB"] >= 90000
                    and hardware["compute_capability"] == 120 and hardware["max_atoms"] == native["atoms"]
                    and hardware["coulomb_neighbors_feature"] is True, "bound GPU or thread profile differs")
        else:
            require(device["rayon_threads"] == expected_threads and native["build"]["gpu"] is True
                    and hardware["max_atoms"] >= native["atoms"]
                    and hardware["coulomb_neighbors_feature"] is True, "bound GPU or thread profile differs")
    require(native["build"]["pme"] and native["build"]["gumol"] and native["runtime_libraries"]
            and all(len(pin)==64 and set(pin)<=set("0123456789abcdef") for pin in native["runtime_libraries"].values()),
            "native build or library identity missing")
    require((native["device"] is None) == (spec["backend"] == "cpu"), "native backend differs")
    previous = [0, 0]
    with (root/"samples.jsonl").open() as samples:
        for step in range(start+1, end+1):
            row = load_json(next(samples, ""))
            require(row["step"] == step and row["time_fs"] == step * timestep and 0 < row["temperature_K"] < math.inf
                    and 0 < row["volume_A3"] < math.inf and 0 <= row["constraint_error"] <= 1e-4,
                    "invalid sample, constraint or clock")
            scheduled = spec["ensemble"] == "npt" and step % 4 == 0
            require((row["trial"] is not None) == scheduled, "pressure proposal schedule differs")
            if scheduled:
                trial = row["trial"]
                cost, uniform = trial["cost"], trial["uniform"]
                require(0 <= uniform < 1 and type(trial["accepted"]) is bool, "invalid pressure decision")
                accepted = cost is not None and (cost <= 0 or uniform == 0 or math.log(uniform) < -cost)
                require(trial["accepted"] == accepted, "pressure decision differs")
            if spec["backend"] == "cpu":
                require(row["device"] is None, "unexpected device counters")
            else:
                for i, channel in enumerate(("pair", "coulomb")):
                    calls, fallback, errors = row["device"][channel]
                    require(calls > previous[i] and fallback == errors == 0, "strict device counters failed")
                    previous[i] = calls
        require(not samples.readline(), "extra segment samples")
    frame_command = [worker, "frames", root/"segment.trr", str(start), str(end),
                     str(spec["frame_every"]), str(native["atoms"])]
    if timestep != 1:
        frame_command.append(str(timestep))
    inspected = subprocess.run(frame_command, capture_output=True, check=True)
    require(load_json(inspected.stdout.decode()) == native["frames"] == (end-start)//spec["frame_every"],
            "trajectory frame count differs")
    checkpoint_boundary(root/"checkpoint.json", spec, native, end)
    return native


def completed_record(root, pin):
    path = root/"attempt.json"
    require(stat.S_ISREG(path.lstat().st_mode), "expected regular attempt record")
    data = path.read_bytes()
    require(digest(data) == pin, "attempt record differs from supplied digest")
    record = load_json(data)
    require(record["schema_version"] == 1 and record["state"] == "completed", "attempt is incomplete")
    return record


def verify_artifacts(root, pin):
    record = completed_record(root, pin)
    files = record["files"]
    start, end = record["start"], record["end"]
    expected = STATIC | OUTPUT | ({"parent.checkpoint"} if start else set())
    require(set(files) == expected and all(identity(root/n) == files[n] for n in expected), "artifact identity mismatch")
    spec = read(root/"spec.json")
    check_spec(spec)
    if "rayon_threads" in spec:
        require(record["host"]["rayon_threads"] == spec["rayon_threads"], "recorded host thread count differs")
    elif "target_host" in spec:
        require(record["host"]["rayon_threads"] == 4, "recorded host thread count differs")
    require(record["spec_sha256"] == files["spec.json"]["sha256"] and spec["worker_sha256"]
            == files["worker"]["sha256"] and all(files[n]["sha256"] == spec["inputs"][r]["sha256"] for r,n in ROLES.items()),
            "specification and snapshot pins differ")
    cadence = spec["frame_every"]
    require(integer(start, 0, spec["total_steps"]-1) and integer(end, start+1, spec["total_steps"])
            and start%cadence == end%cadence == 0, "invalid recorded boundaries")
    if start:
        require(record["parent"]["checkpoint_sha256"] == files["parent.checkpoint"]["sha256"], "parent checkpoint differs")
    else:
        require(record["parent"] is None, "unexpected parent")
    return record, spec


def verify(root, pin, worker):
    record, spec = verify_artifacts(root, pin)
    require(sha(worker) == spec["worker_sha256"], "verification worker differs from specification")
    row = select(worker, root/"study.toml", root/"matrix.csv", spec)
    cell, config = controls(spec, row, record["spec_sha256"])
    require(canonical(cell) == (root/"cell.json").read_bytes() and canonical(config) == (root/"control.json").read_bytes()
            and row["run_id"] == record["run_id"], "matrix or numerical controls differ")
    check_outputs(root, spec, worker, record["start"], record["end"])
    return record


def execute(worker, root, spec, start, end, lock_fd):
    def limits():
        signal.alarm(spec["wall_seconds"])
        for kind, key in ((resource.RLIMIT_AS, "address_space_mib"), (resource.RLIMIT_FSIZE, "file_limit_mib")):
            bound = spec[key]*1024**2
            resource.setrlimit(kind, (bound, bound))
    env = {
        k: os.environ[k]
        for k in (
            "PATH",
            "LD_LIBRARY_PATH",
            "CUDA_VISIBLE_DEVICES",
            "GUMOL_STUDY_PME_SPACING",
            "GUMOL_GPU_NEIGHBORS",
            "GUMOL_GPU_CONSTRAINTS",
            "GUMOL_GPU_BONDED",
            "GUMOL_GPU_EXCLUSIONS",
            "GUMOL_GPU_FUSED_NONBONDED",
            "GUMOL_GPU_INTEGRATOR",
            "GUMOL_GPU_PME",
            "GUMOL_CUFFT_LIB",
            "GUMOL_PRINT_PROFILE",
        )
        if k in os.environ
    }
    threads = spec.get("rayon_threads", 4 if "target_host" in spec else 1)
    env.update(RAYON_NUM_THREADS=str(threads), LC_ALL="C")
    before = time.monotonic()
    with (root/"native.json").open("xb") as out, (root/"stderr.log").open("xb") as err:
        proc = subprocess.Popen([worker, "segment", str(start), str(end)], cwd=root, stdout=out, stderr=err,
                                env=env, preexec_fn=limits, pass_fds=(lock_fd,))
        timed_out = False
        try:
            while True:
                pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-before >= spec["wall_seconds"]:
                    timed_out = True
                    proc.kill()
                    _, status, usage = os.wait4(proc.pid, 0)
                    break
                time.sleep(.1)
        except BaseException:
            proc.kill()
            proc.wait()
            raise
        proc.returncode = os.waitstatus_to_exitcode(status)
    return {"exit_code": proc.returncode, "timed_out": timed_out or proc.returncode == -signal.SIGALRM, "wall_seconds": time.monotonic()-before,
            "peak_rss_KiB": usage.ru_maxrss}


def failed_files(root):
    return {name: identity(root/name) for name in sorted(STATIC | OUTPUT | {"parent.checkpoint"})
            if (root/name).exists()}


def failure(root, pin):
    require(identity(root/"attempt.json")["sha256"] == pin, "failure record differs")
    record = read(root/"attempt.json")
    require(record["schema_version"] == 1 and record["state"] in ("failed", "interrupted") and record["error"]
            and record["partial_files"] == failed_files(root), "failure state or retained outputs differ")
    return {"status": "verified", "state": record["state"], "stage": record["stage"], "error": record["error"]}


def run(args, snapshot_root=None):
    root, worker, source = args.attempt.resolve(), args.worker.resolve(strict=True), args.spec.resolve(strict=True)
    root.mkdir(mode=0o700)
    sync_dir(root.parent)
    with (root/".lock").open("xb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        record = {"schema_version": 1, "attempt": root.name, "state": "prepared", "created": timestamp(),
                  "spec_sha256": args.spec_sha256, "host": host(), "parent": None, "stage": "snapshot"}
        try:
            record["producer"] = {"runner_sha256": sha(Path(__file__)), "helper_sha256": sha(Path(__file__).with_name("phase2.py")),
                                  "python": sys.version, "interpreter_sha256": sha(Path(sys.executable))}
            publish(root/"attempt.json", record)
            snapshot(source, root/"spec.json", args.spec_sha256)
            spec = read(root/"spec.json")
            check_spec(spec)
            if "rayon_threads" in spec:
                record["host"]["rayon_threads"] = spec["rayon_threads"]
            elif "target_host" in spec:
                record["host"]["rayon_threads"] = 4
            for role, name in ROLES.items():
                ref = spec["inputs"][role]
                input_path = source.parent/ref["path"] if snapshot_root is None else snapshot_root/name
                snapshot(input_path, root/name, ref["sha256"])
            snapshot(worker, root/"worker", spec["worker_sha256"])
            row = select(root/"worker", root/"study.toml", root/"matrix.csv", spec)
            cell, config = controls(spec, row, args.spec_sha256)
            publish(root/"cell.json", cell)
            publish(root/"control.json", config)
            record.update(run_id=row["run_id"], stage="parent")
            start = 0
            require((args.parent is None) == (args.parent_sha256 is None), "parent path and parent digest must be supplied together")
            if args.parent is not None:
                parent = verify(args.parent, args.parent_sha256, worker)
                require(parent["spec_sha256"] == args.spec_sha256 and parent["host"] == record["host"],
                        "incompatible parent specification or runtime")
                start = parent["end"]
                pin = parent["files"]["checkpoint.json"]["sha256"]
                snapshot(args.parent/"checkpoint.json", root/"parent.checkpoint", pin)
                record["parent"] = {"record_sha256": args.parent_sha256, "checkpoint_sha256": pin}
            end = args.end
            require(integer(end, start+1, spec["total_steps"]) and end % spec["frame_every"] == 0, "invalid segment end")
            record.update(state="running", stage="propagate", start=start, end=end, started=timestamp(),
                          command=["./worker", "segment", str(start), str(end)])
            publish(root/"attempt.json", record)
            record["resource_use"] = execute(root/"worker", root, spec, start, end, lock.fileno())
            require(record["resource_use"]["exit_code"] == 0 and not record["resource_use"]["timed_out"],
                    "native segment failed or exceeded its wall limit")
            record["stage"] = "finalize"
            native = check_outputs(root, spec, worker, start, end)
            if start:
                previous_native = read(args.parent/"native.json")
                require(all(native[k] == previous_native[k] for k in ("device","build","runtime_libraries","atoms","constraints")),
                        "resumed runtime differs from parent")
            names = STATIC | OUTPUT | ({"parent.checkpoint"} if start else set())
            for name in names:
                with (root/name).open("rb") as f:
                    os.fsync(f.fileno())
            record["files"] = {n: identity(root/n) for n in sorted(names)}
            require(record["files"]["spec.json"]["sha256"] == args.spec_sha256 and
                    record["files"]["worker"]["sha256"] == spec["worker_sha256"] and
                    all(record["files"][name]["sha256"] == spec["inputs"][role]["sha256"] for role,name in ROLES.items()) and
                    record["files"]["control.json"]["sha256"] == digest(canonical(config)) and
                    record["files"]["cell.json"]["sha256"] == digest(canonical(cell)) and
                    (not start or record["files"]["parent.checkpoint"]["sha256"] == record["parent"]["checkpoint_sha256"]),
                    "execution inputs changed before publication")
            record.update(state="completed", stage="published", finished=timestamp())
            publish(root/"attempt.json", record)
            return {"status": "ok", "attempt_sha256": sha(root/"attempt.json"), "start": start,
                    "end": end, "run_complete": start == 0 and end == spec["total_steps"]}
        except BaseException as exc:
            record["partial_files"] = failed_files(root)
            record.update(state="interrupted" if isinstance(exc, KeyboardInterrupt) else "failed",
                          error=str(exc) or type(exc).__name__, finished=timestamp())
            publish(root/"attempt.json", record)
            raise


def resume(args):
    parent = args.parent.resolve(strict=True)
    record = completed_record(parent, args.parent_sha256)
    request = argparse.Namespace(worker=args.worker, spec=parent / "spec.json", attempt=args.attempt,
                                 spec_sha256=record["spec_sha256"], end=args.end,
                                 parent=parent, parent_sha256=args.parent_sha256)
    # The normal run path verifies all parent artifacts before restoring the checkpoint.
    return run(request, snapshot_root=parent)


def replay(args):
    worker = args.worker.resolve(strict=True)
    record = verify(args.original, args.record_sha256, worker)
    if record["parent"]:
        require(args.parent is not None and args.parent_sha256 == record["parent"]["record_sha256"],
                "replay requires the recorded parent digest")
    else:
        require(args.parent is None and args.parent_sha256 is None, "initial replay has no parent")
    request = argparse.Namespace(worker=worker, attempt=args.attempt, spec=args.original/"spec.json",
                                 spec_sha256=record["spec_sha256"], end=record["end"],
                                 parent=args.parent, parent_sha256=args.parent_sha256)
    result = run(request, snapshot_root=args.original)
    reproduced = verify(args.attempt, result["attempt_sha256"], worker)
    matches = {n:record["files"][n] == reproduced["files"][n] for n in ("samples.jsonl","segment.trr","checkpoint.json")}
    require(all(matches.values()), f"replay differs: {matches}")
    return {"status":"ok","source_record_sha256":args.record_sha256,"replay_record_sha256":result["attempt_sha256"],
            "byte_identical":matches}


def reconcile(root):
    with (root/".lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        record = read(root/"attempt.json")
        require(record["state"] in ("prepared", "running"), "attempt already terminal")
        record.update(state="interrupted", partial_files=failed_files(root), error="writer exited without final publication", finished=timestamp())
        publish(root/"attempt.json", record)
    return {"status": "interrupted", "attempt_sha256": sha(root/"attempt.json")}


def chain(roots, pin, worker):
    require(roots, "empty segment chain")
    previous = None
    for root in reversed(roots):
        record = verify_artifacts(root, pin)[0] if worker is None else verify(root, pin, worker)
        if previous:
            require(previous["parent"] and previous["start"] == record["end"] and previous["spec_sha256"] == record["spec_sha256"]
                    and previous["host"] == record["host"] and previous["parent"]["checkpoint_sha256"] ==
                    record["files"]["checkpoint.json"]["sha256"], "segment lineage differs")
        else:
            end = record["end"]
        previous = record
        pin = record["parent"]["record_sha256"] if record["parent"] else None
    require(pin is None and previous["start"] == 0, "chain missing initial segment")
    return {"status": "ok", "segments": len(roots), "end": end,
            "run_complete": end == read(roots[-1]/"spec.json")["total_steps"]}


def specification(args):
    spec = {k:getattr(args,k) for k in ("stage","protein","condition","replicate_seed","temperature_k",
            "ensemble","backend","frame_every","total_steps","wall_seconds","address_space_mib","file_limit_mib")}
    profile = PROFILE if args.timestep_fs == 1 else NVT_2FS_PROFILE
    spec.update(version=1, purpose="engineering", profile=profile, worker_sha256=sha(args.worker), inputs={})
    if getattr(args, "target_host", None) is not None:
        spec.update(version=2, target_host=args.target_host)
    if getattr(args, "rayon_threads", None) is not None:
        spec["rayon_threads"] = args.rayon_threads
    for role in ROLES:
        path = getattr(args,role).resolve(strict=True)
        spec["inputs"][role] = {"path":str(path), "sha256":sha(path)}
    origin, pin = getattr(args, "origin", None), getattr(args, "origin_sha256", None)
    require((origin is None) == (pin is None), "supply an origin and its independently retained digest together")
    if origin is not None:
        spec.update(version=3, origin={"record": origin.read_bytes().decode("utf-8"), "sha256": pin})
    check_spec(spec)
    select(args.worker.resolve(),args.study,args.matrix,spec)
    return spec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    plan = sub.add_parser("plan")
    plan.add_argument("worker", type=Path)
    plan.add_argument("manifest", type=Path)
    plan.add_argument("--matrix", type=Path, default=DEFAULT_MATRIX)
    specification_parser = sub.add_parser("specification", help="describe and pin one explicitly scoped engineering cell")
    for name in ("worker","study","topology","coordinates","selections"):
        specification_parser.add_argument(name,type=Path)
    specification_parser.add_argument("--matrix",type=Path,default=DEFAULT_MATRIX)
    specification_parser.add_argument("--origin", type=Path, help="Phase 6 release or synthetic rehearsal record")
    specification_parser.add_argument("--origin-sha256", help="independently retained digest of the origin file")
    for name in ("stage","protein","condition","ensemble","backend"):
        specification_parser.add_argument("--"+name,required=True)
    for name in ("replicate-seed","frame-every","total-steps","wall-seconds","address-space-mib","file-limit-mib"):
        specification_parser.add_argument("--"+name,required=True,type=int)
    specification_parser.add_argument("--temperature-k",required=True,type=float)
    specification_parser.add_argument("--timestep-fs", type=int, choices=(1, 2), default=1,
                                      help="engineering timestep in fs (2 fs requires fixed-cell NVT)")
    specification_parser.add_argument("--target-host", choices=("rtx-pro-6000", "a100", "h100", "l4"),
                                      help="bind a strict-GPU segment to an audited GPU profile")
    specification_parser.add_argument("--rayon-threads", type=int,
                                      help="explicit Rayon worker thread count for CPU/PME execution")
    launch = sub.add_parser("run")
    for name in ("worker", "spec", "attempt"):
        launch.add_argument(name, type=Path)
    launch.add_argument("--spec-sha256", required=True)
    launch.add_argument("--end", required=True, type=int)
    launch.add_argument("--parent", type=Path)
    launch.add_argument("--parent-sha256")
    resume_parser = sub.add_parser("resume", help="advance a verified parent using its retained inputs")
    for name in ("worker", "parent", "attempt"):
        resume_parser.add_argument(name, type=Path)
    resume_parser.add_argument("--parent-sha256", required=True)
    resume_parser.add_argument("--end", type=int, required=True)
    verify_parser = sub.add_parser("verify-chain")
    verify_parser.add_argument("worker", type=Path)
    verify_parser.add_argument("attempts", nargs="+", type=Path)
    verify_parser.add_argument("--record-sha256", required=True)
    copy = sub.add_parser("replay")
    for name in ("worker","original","attempt"):
        copy.add_argument(name,type=Path)
    copy.add_argument("--record-sha256",required=True)
    copy.add_argument("--parent",type=Path)
    copy.add_argument("--parent-sha256")
    failed = sub.add_parser("verify-failure")
    failed.add_argument("attempt", type=Path)
    failed.add_argument("--record-sha256", required=True)
    sub.add_parser("reconcile").add_argument("attempt", type=Path)
    args = parser.parse_args()
    if args.command == "plan":
        return {"schema_version": 1, "cells": matrix(args.worker.resolve(), args.manifest, args.matrix)}
    if args.command == "specification":
        return specification(args)
    if args.command == "run":
        return run(args)
    if args.command == "resume":
        return resume(args)
    if args.command == "replay":
        return replay(args)
    if args.command == "verify-failure":
        return failure(args.attempt, args.record_sha256)
    if args.command == "reconcile":
        return reconcile(args.attempt)
    return chain(args.attempts, args.record_sha256, args.worker.resolve(strict=True))


if __name__ == "__main__":
    try:
        print(json.dumps(main(), allow_nan=False))
    except (ValueError, OSError, KeyError, TypeError, subprocess.SubprocessError, KeyboardInterrupt) as exc:
        print(json.dumps({"status": "error", "error": str(exc) or type(exc).__name__}))
        sys.exit(1)
