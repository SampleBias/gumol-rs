#!/usr/bin/env python3
"""Run curated Gumol study cases. Requires Python 3.11+ and Cargo."""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import signal
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib

ROOT = Path(__file__).resolve().parent.parent
CASES = ROOT / "tests" / "cases"
SUITES = ("quick", "full", "gpu", "long")


def safe_path(root: Path, value: str) -> Path:
    path = Path(value)
    if not value or path.is_absolute() or ".." in path.parts:
        raise ValueError(f"unsafe relative path: {value!r}")
    resolved = (root / path).resolve()
    if not resolved.is_relative_to(root.resolve()):
        raise ValueError(f"path escapes run directory: {value!r}")
    return resolved


def load_cases() -> list[dict]:
    cases = []
    ids = set()
    for path in sorted(CASES.glob("*/case.toml")):
        with path.open("rb") as file:
            case = tomllib.load(file)
        required = {"schema_version", "id", "title", "difficulty", "suites", "classification", "features", "reference", "seed", "steps"}
        if set(case) != required or case["schema_version"] != 1:
            raise ValueError(f"{path}: invalid case fields or schema version")
        if not re.fullmatch(r"[a-z0-9_]+", case["id"]) or case["id"] in ids:
            raise ValueError(f"{path}: invalid or duplicate case id")
        ids.add(case["id"])
        if case["difficulty"] not in ("easy", "medium", "hard") or case["classification"] not in ("software", "reference", "exploratory", "performance"):
            raise ValueError(f"{path}: invalid difficulty or classification")
        if not case["suites"] or not set(case["suites"]) <= set(SUITES) or not case["steps"]:
            raise ValueError(f"{path}: invalid suites or no steps")
        names = set()
        for step in case["steps"]:
            allowed = {"name", "kind", "args", "exit_code", "json_equal", "absent", "present", "xyz_frames", "energy_steps", "timeout_seconds", "workdir"}
            if not set(step) <= allowed or not {"name", "kind", "args", "exit_code"} <= set(step):
                raise ValueError(f"{path}: invalid step fields")
            if not re.fullmatch(r"[a-z0-9_]+", step["name"]) or step["name"] in names:
                raise ValueError(f"{path}: invalid or duplicate step name")
            names.add(step["name"])
            if step["kind"] not in ("cli", "cargo") or not isinstance(step["args"], list) or not all(isinstance(x, str) for x in step["args"]):
                raise ValueError(f"{path}: invalid step kind or arguments")
            if step["kind"] == "cargo" and (not step["args"] or step["args"][0] not in ("test", "bench")):
                raise ValueError(f"{path}: cargo steps must run tests or benchmarks")
            if step["kind"] == "cargo" and step["args"][0] == "bench" and case["classification"] != "performance":
                raise ValueError(f"{path}: benchmark steps must be classified as performance")
            if step.get("workdir", "repository") not in ("repository", "isolated"):
                raise ValueError(f"{path}: invalid working directory")
        case["directory"] = path.parent
        cases.append(case)
    if not cases:
        raise ValueError("no case manifests found")
    return cases


def check_cli(step: dict, work: Path, result: subprocess.CompletedProcess) -> None:
    expected = step.get("json_equal")
    if expected is not None:
        if not result.stdout.endswith("\n") or len(result.stdout.splitlines()) != 1:
            raise ValueError("stdout must contain one newline-terminated JSON object")
        data = json.loads(result.stdout, parse_constant=lambda s: (_ for _ in ()).throw(ValueError(f"invalid JSON number: {s}")))
        if not isinstance(data, dict):
            raise ValueError("stdout must contain one JSON object")
        for key, value in expected.items():
            if key not in data or type(data[key]) is not type(value) or data[key] != value:
                raise ValueError(f"JSON {key}: expected {value!r}, got {data.get(key)!r}")
    for name in step.get("absent", []):
        if safe_path(work, name).exists():
            raise ValueError(f"unexpected file: {name}")
    for name in step.get("present", []):
        path = safe_path(work, name)
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty file: {name}")
    if "energy_steps" in step:
        check = step["energy_steps"]
        rows = [line.split() for line in safe_path(work, check["path"]).read_text().splitlines() if line and not line.startswith("#")]
        if any(len(row) != 4 for row in rows) or [int(row[0]) for row in rows] != check["steps"]:
            raise ValueError("energy output has incorrect rows or cadence")
        if not all(math.isfinite(float(value)) for row in rows for value in row[1:]):
            raise ValueError("energy output has non-finite values")
    if "xyz_frames" in step:
        check = step["xyz_frames"]
        lines = safe_path(work, check["path"]).read_text().splitlines()
        i = frames = 0
        while i < len(lines):
            count = int(lines[i]); i += 1
            if count != check["atoms"] or i + count >= len(lines):
                raise ValueError("invalid XYZ frame or atom count")
            i += 1  # comment line
            for line in lines[i:i + count]:
                fields = line.split()
                if len(fields) < 4 or not all(math.isfinite(float(x)) for x in fields[1:4]):
                    raise ValueError("invalid XYZ atom coordinates")
            i += count
            frames += 1
        if frames != check["frames"]:
            raise ValueError(f"XYZ frames: expected {check['frames']}, got {frames}")


def command(args: list[str], cwd: Path, env: dict, timeout: int) -> subprocess.CompletedProcess:
    process = subprocess.Popen(args, cwd=cwd, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True, errors="replace", start_new_session=(os.name == "posix"))
    try:
        stdout, stderr = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        if os.name == "posix":
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        else:
            process.kill()
        stdout, stderr = process.communicate()
        raise subprocess.TimeoutExpired(args, timeout, output=stdout, stderr=stderr)
    return subprocess.CompletedProcess(args, process.returncode, stdout, stderr)


def run_case(case: dict, destination: Path, binary: Path | None, default_timeout: int) -> dict:
    folder = destination / case["id"]
    work = folder / "work"
    work.mkdir(parents=True)
    input_dir = case["directory"] / "input"
    if input_dir.exists():
        shutil.copytree(input_dir, work, dirs_exist_ok=True)
    shutil.copy2(case["directory"] / "case.toml", folder / "case.toml")
    input_hashes = {str(path.relative_to(work)): hashlib.sha256(path.read_bytes()).hexdigest()
                    for path in sorted(work.rglob("*")) if path.is_file()}
    outcomes = []
    for step in case["steps"]:
        env = os.environ.copy()
        env.setdefault("RAYON_NUM_THREADS", "4")
        env["CARGO_TERM_COLOR"] = "never"
        if "gpu" in case["suites"]:
            env["GUMOL_REQUIRE_GPU"] = "1"
        args = ([str(binary)] if step["kind"] == "cli" else ["cargo"]) + step["args"]
        cwd = work if step["kind"] == "cli" or step.get("workdir") == "isolated" else ROOT
        if step["kind"] == "cargo" and cwd == work:
            args[2:2] = ["--manifest-path", str(ROOT / "Cargo.toml")]
        started = time.monotonic()
        failure = None
        result = None
        test_counts = None
        try:
            result = command(args, cwd, env, step.get("timeout_seconds", default_timeout))
            if result.returncode != step["exit_code"]:
                raise ValueError(f"exit code {result.returncode}, expected {step['exit_code']}")
            if step["kind"] == "cli":
                check_cli(step, work, result)
            elif step["args"][0] == "test":
                summaries = re.findall(r"test result: ok\. (\d+) passed; (\d+) failed; (\d+) ignored;", result.stdout)
                if not summaries or sum(int(summary[0]) for summary in summaries) == 0:
                    raise ValueError("Cargo completed without running a passing test")
                test_counts = {"passed": sum(int(s[0]) for s in summaries), "failed": sum(int(s[1]) for s in summaries), "ignored": sum(int(s[2]) for s in summaries)}
                if "gpu" in case["suites"] and "SKIPPED CUDA" in (result.stdout + result.stderr):
                    raise ValueError("GPU execution was skipped")
        except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
            failure = str(exc)
            if isinstance(exc, subprocess.TimeoutExpired):
                result = subprocess.CompletedProcess(args, -1, exc.stdout or "", exc.stderr or "")
        elapsed = time.monotonic() - started
        for stream in ("stdout", "stderr"):
            data = getattr(result, stream, "") if result else ""
            if isinstance(data, bytes):
                data = data.decode(errors="replace")
            (folder / f"{step['name']}.{stream}.log").write_text(data or "")
        outcomes.append({"name": step["name"], "status": "fail" if failure else "pass", "command": args, "cwd": str(cwd), "elapsed_seconds": round(elapsed, 6), "exit_code": result.returncode if result else None, "error": failure, "tests": test_counts})
        if failure:
            break
    status = "fail" if any(s["status"] == "fail" for s in outcomes) else ("measured" if case["classification"] == "performance" else "pass")
    return {"id": case["id"], "title": case["title"], "difficulty": case["difficulty"], "classification": case["classification"], "features": case["features"], "reference": case["reference"], "seed": case["seed"], "status": status, "steps": outcomes, "artifacts": str(work), "manifest_sha256": hashlib.sha256((folder / "case.toml").read_bytes()).hexdigest(), "input_sha256": input_hashes}


def version(args: list[str]) -> str | None:
    try:
        return subprocess.run(args, cwd=ROOT, capture_output=True, text=True, timeout=10, check=True).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None


def write_html_report(destination: Path, record: dict) -> None:
    """Write a self-contained browser view alongside results.json."""
    data = json.dumps(record, allow_nan=False).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    page = r'''<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Gumol test results</title>
<style>
:root{color-scheme:light dark;font:15px system-ui,sans-serif}body{max-width:1100px;margin:2rem auto;padding:0 1rem;background:Canvas;color:CanvasText}
h1{margin-bottom:.25rem}.muted{opacity:.72}.summary,.case,.step{border:1px solid color-mix(in srgb,CanvasText 20%,transparent);border-radius:9px;padding:1rem;margin:1rem 0}
.summary{display:flex;gap:1.5rem;flex-wrap:wrap}.pill{font-weight:700}.pass{color:#2e9b59}.fail{color:#e05252}.measured{color:#c78b17}.case h2{margin:.1rem 0}.step{margin:.6rem 0;padding:.75rem}.meta{font-size:.9rem;opacity:.8}code,pre{font-family:ui-monospace,monospace}pre{white-space:pre-wrap;overflow-wrap:anywhere;max-height:28rem;overflow:auto;background:color-mix(in srgb,CanvasText 6%,Canvas);padding:.8rem;border-radius:5px}a{margin-right:1rem}
</style><body><h1>Gumol test results</h1><div id="app"></div>
<script type="application/json" id="results">__RESULTS__</script>
<script>
const d=JSON.parse(document.querySelector('#results').textContent), esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const cases=d.results||[], counts={pass:0,fail:0,measured:0};cases.forEach(c=>counts[c.status]=(counts[c.status]||0)+1);
let html=`<div class="summary"><span><b>${cases.length}</b> cases</span>${Object.entries(counts).map(([k,v])=>`<span class="pill ${k}">${v} ${k}</span>`).join('')}<span class="muted">Suite: ${esc(d.suite)} · Started: ${esc(d.started_utc||'')}</span></div>`;
html+=`<p class="meta">Revision ${esc(d.revision||'unknown')} · ${esc(d.platform||'')} · ${esc(d.rustc||'')}</p>`;
for(const c of cases){html+=`<section class="case"><h2><span class="pill ${esc(c.status)}">${esc(c.status.toUpperCase())}</span> ${esc(c.title)}</h2><div class="meta">${esc(c.id)} · ${esc(c.classification)} · ${esc(c.difficulty)}</div>`;
for(const s of c.steps||[]){const t=s.tests||{};html+=`<div class="step"><b class="pill ${esc(s.status)}">${esc(s.status.toUpperCase())}</b> ${esc(s.name)} <span class="meta">${Number(s.elapsed_seconds||0).toFixed(2)} s · exit ${esc(s.exit_code)}</span><p><code>${esc((s.command||[]).join(' '))}</code></p>${s.error?`<p class="fail">${esc(s.error)}</p>`:''}${s.tests?`<p>${t.passed} passed · ${t.failed} failed · ${t.ignored} ignored</p>`:''}<a href="${encodeURI(c.id+'/'+s.name+'.stdout.log')}">stdout log</a><a href="${encodeURI(c.id+'/'+s.name+'.stderr.log')}">stderr log</a></div>`}
html+='</section>'}document.querySelector('#app').innerHTML=html;
</script></body></html>'''.replace("__RESULTS__", data)
    (destination / "index.html").write_text(page)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=SUITES, default="quick")
    parser.add_argument("--case", action="append", help="Select case ID; may be repeated")
    parser.add_argument("--list", action="store_true", help="List selected cases without running")
    parser.add_argument("--output-dir", type=Path, help="New results directory outside the repository")
    parser.add_argument("--timeout", type=int, default=1800, help="Timeout per step in seconds")
    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error("--timeout must be positive")
    try:
        cases = load_cases()
        known = {case["id"] for case in cases}
        if args.case and not set(args.case) <= known:
            raise ValueError(f"unknown case IDs: {sorted(set(args.case) - known)}")
        selected = [c for c in cases if (c["id"] in args.case if args.case else args.suite in c["suites"])]
        if not selected:
            raise ValueError("no cases selected")
        if args.list:
            for case in selected:
                print(f"{case['id']:<24} {case['difficulty']:<6} {case['classification']:<11} {case['title']}")
            return 0
        if args.output_dir:
            destination = args.output_dir.resolve()
            if destination.is_relative_to(ROOT):
                raise ValueError("results directory must be outside the repository")
            destination.mkdir(parents=True, exist_ok=False)
        else:
            destination = Path(tempfile.mkdtemp(prefix="gumol-cases-"))
        revision = version(["git", "rev-parse", "HEAD"])
        status = version(["git", "status", "--porcelain"])
        selected_ids = {case["id"] for case in selected}
        record = {"schema_version": 1, "suite": args.suite, "started_utc": dt.datetime.now(dt.timezone.utc).isoformat(), "revision": revision, "working_tree_dirty": bool(status) if status is not None else None, "platform": platform.platform(), "python": platform.python_version(), "rustc": version(["rustc", "--version"]), "cargo": version(["cargo", "--version"]), "rayon_threads": os.environ.get("RAYON_NUM_THREADS", "4"), "results": [], "skipped": [{"id": c["id"], "status": "skipped", "reason": "not selected"} for c in cases if c["id"] not in selected_ids]}
        binary = None
        if any(step["kind"] == "cli" for case in selected for step in case["steps"]):
            print("Building release CLI with PME support...", flush=True)
            env = os.environ.copy(); env["CARGO_TERM_COLOR"] = "never"
            build = command(["cargo", "build", "--locked", "--release", "--features", "pme", "--bin", "gumol"], ROOT, env, args.timeout)
            (destination / "build.stdout.log").write_text(build.stdout)
            (destination / "build.stderr.log").write_text(build.stderr)
            if build.returncode:
                raise ValueError(f"CLI build failed; see {destination / 'build.stderr.log'}")
            # Ask Cargo for its target directory rather than assuming it is in the repository.
            metadata = command(["cargo", "metadata", "--no-deps", "--format-version", "1"], ROOT, env, args.timeout)
            if metadata.returncode:
                raise ValueError("cargo metadata failed")
            binary = Path(json.loads(metadata.stdout)["target_directory"]) / "release" / ("gumol.exe" if os.name == "nt" else "gumol")
            record["binary_sha256"] = hashlib.sha256(binary.read_bytes()).hexdigest()
        if any("gpu" in case["suites"] for case in selected):
            record["gpu"] = version(["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"])
        for case in selected:
            print(f"Running {case['id']}...", flush=True)
            result = run_case(case, destination, binary, args.timeout)
            record["results"].append(result)
            (destination / "results.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
            write_html_report(destination, record)
            print(f"  {result['status']}" + (f": {result['steps'][-1]['error']}" if result['status'] == 'fail' else ""), flush=True)
        record["finished_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
        (destination / "results.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        write_html_report(destination, record)
        print(f"Results: {destination}")
        return 1 if any(c["status"] == "fail" for c in record["results"]) else 0
    except (ValueError, OSError, subprocess.SubprocessError, tomllib.TOMLDecodeError) as exc:
        print(f"case runner error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
