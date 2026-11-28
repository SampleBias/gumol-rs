"""Recount both endpoint force reads and the common-origin potential-energy differences."""
import argparse
from datetime import datetime
import gzip
import math
from pathlib import Path

import numpy as np
from openmm.app.internal.amber_file_parser import PrmtopLoader

from endpoint_reference import (ARMS, GRIDS, LEGACY_PIN, LEGACY_PREPARATION, LIMITS, RESTART, RESTART_PIN,
                                check, endpoint_records, read, record_arguments, record_options, sha, write)


def provider(work, kind, rate):
    job = read(work / (kind + "-job.json"))
    status = read(work / (kind + "-status.json"))
    start, finish = [datetime.fromisoformat(status[k]) for k in ("created_at", "finished_at")]
    elapsed = (finish - start).total_seconds()
    minutes = math.ceil(elapsed / 60)
    pin = sha(work / (kind + "-output.tar.gz"))
    log = (work / (kind + "-provider.log")).read_text()
    check(status["stage"] == "COMPLETED" and pin + "  output.tar.gz" in log and job["attempts"] == 1
          and sha(work / (kind + "-input.tar.gz")) == job["input_sha256"], "invalid provider receipt")
    return {**job, **status, "output_sha256": pin, "provider_log_sha256": sha(work / (kind + "-provider.log")),
            "rounded_minutes_including_startup": minutes, "estimate_usd": minutes * rate / 60}


def assess_force(native, ref, absolute, relative, topology, failure_file):
    check(native.shape == ref.shape == (topology.getNumAtoms(), 3) and np.isfinite(native).all() and np.isfinite(ref).all(),
          "nonfinite or incomplete force data")
    diff = np.abs(native - ref)
    bound = absolute + relative * abs(ref)
    ratio = diff / bound

    def describe(i, j):
        return dict(atom_one_based=int(i) + 1, atom=topology.getAtomName(i).strip(),
                    residue=topology.getResidueLabel(iAtom=i).strip(),
                    residue_one_based=int(topology.getResidueNumber(i)), axis="xyz"[j],
                    reference=float(ref[i, j]), observed=float(native[i, j]),
                    abs_error=float(diff[i, j]), limit=float(bound[i, j]), ratio=float(ratio[i, j]))

    failures = np.argwhere(diff > bound)
    record = dict(components=int(ref.size), failed_components=len(failures),
                  component_rms_error=float(np.sqrt(np.mean(diff**2))),
                  largest_abs_error=describe(*np.unravel_index(diff.argmax(), diff.shape)),
                  closest_to_limit=describe(*np.unravel_index(ratio.argmax(), ratio.shape)))
    if len(failures):
        import json
        with gzip.open(failure_file, "xt") as out:
            for i, j in failures:
                out.write(json.dumps(describe(i, j), allow_nan=False) + "\n")
        record["failures_file"] = failure_file.name
        record["failures_sha256"] = sha(failure_file)
    return record


def reference_energies(meta, lj):
    terms = meta["energy_terms_kj_mol"]
    result = {k: terms[k] for k in ("bonds", "angles", "torsions")}
    result.update(lj_pairs=lj["lj_pairs"], lj_tail=lj["lj_tail"],
                  coulomb=terms["direct_nonbonded"] + terms["reciprocal_pme"] - lj["lj_including_tail"])
    check(math.isclose(sum(result.values()), meta["total_potential_kj_mol"], rel_tol=0., abs_tol=1e-7),
          "reference energy terms do not close")
    return result


def energy_changes(arms, index):
    origin, second = [arms[arm] for arm in ARMS]
    changes = {}
    for term in origin["reference_energy_kj_mol"]:
        expected = second["reference_energy_kj_mol"][term] - origin["reference_energy_kj_mol"][term]
        observed = (second["native_reads"][index]["energy_terms_kj_mol"][term]
                    - origin["native_reads"][index]["energy_terms_kj_mol"][term])
        bound = 0.01 + 0.00001 * abs(expected)
        check(math.isfinite(observed) and math.isfinite(expected), "nonfinite energy change")
        changes[term] = dict(reference=expected, native=observed, error=abs(observed-expected),
                             limit=bound, passed=abs(observed-expected) <= bound)
    return changes


def evaluate(work, topology_path, preparation=LEGACY_PREPARATION, pin=LEGACY_PIN, restart=RESTART, restart_pin=RESTART_PIN):
    prep, restart_arms = endpoint_records(preparation, pin, restart, restart_pin)
    limits = read(LIMITS)["force_limits"]
    jobs = {name: provider(work, name, rate) for name, rate in (("cpu", .03), ("gpu", 2.75))}
    gpu_root = work / "gpu-return"
    device = (gpu_root / "device.txt").read_text().strip()
    check("RTX PRO 6000 Blackwell" in device, "wrong device")
    lj = read(work / "lj-energy.json")
    check(lj["topology_sha256"] == sha(topology_path) and lj["platform"] == "Reference", "wrong LJ source")
    topology = PrmtopLoader(str(topology_path))
    shape = (prep["native"]["atoms"], 3)
    check(topology.getNumAtoms() == shape[0] and sha(topology_path) == prep["topology_sha256"], "preparation topology differs")
    arms = {}
    for arm in ARMS:
        target = work / arm
        info = read(target / "input.json")
        cpu = work / "cpu-return" / arm
        gpu = gpu_root / arm
        raw = read(gpu / "receipt.json")
        log = (work / "gpu-provider.log").read_text()
        control = restart_arms[arm]
        check(control["restart_passed"] and info["arm"] == arm and info["step"] == control["steps"]
              and info["thermostat_setting_K"] == control["target_k"]
              and info["sha256"]["coordinates"] == prep["coordinate_sha256"]
              and info["terminal_sha256"] == control["terminal_sha256"]
              and info["sha256"]["spec"] == control["spec_sha256"] and info["sha256"]["worker"] == control["worker_sha256"]
              and info["sha256"]["checkpoint"] == control["split_vs_uninterrupted"]["checkpoint.json"]["segmented_sha256"],
              "endpoint differs from the selected restart and preparation")
        for record in (info, raw):
            check(record.get("preparation_sha256", LEGACY_PIN) == pin, "wrong preparation record")
        if pin != LEGACY_PIN or "preparation_sha256" in raw:
            check(raw["constraints"] == prep["geometry"]["constraint_count"] and raw["preparation"] == prep["label"]
                  and raw["coordinate_sha256"] == prep["coordinate_sha256"] and raw["topology_sha256"] == prep["topology_sha256"],
                  "native preparation inventory differs")
        check(info.get("atoms", shape[0]) == shape[0] and info["sha256"]["topology"] == lj["topology_sha256"] and lj["geometry_sha256"][arm] == info["geometry_sha256"]
              and info["geometry_sha256"] == sha(target / "geometry.npz") and info["frame_sha256"] == sha(target / "frame.npz")
              and raw["checkpoint_sha256"] == info["sha256"]["checkpoint"] and raw["worker_sha256"] == jobs["gpu"]["worker_sha256"]
              and raw["step"] == info["step"] and raw["atoms"] == shape[0] and raw["geometry_verified"]
              and raw["hardware"]["coulomb_neighbors_feature"] and raw["hardware"]["compute_capability"] == 120
              and sha(gpu / "receipt.json") + f"  returned/{arm}/receipt.json" in log, "endpoint identity differs")
        refs = {}
        meshes = {}
        for level, grid in GRIDS.items():
            meshes[level] = meta = read(cpu / (level + ".json"))
            path = cpu / (level + ".npy")
            check(tuple(meta["mesh"]) == grid and meta["alpha_per_nm"] == 4.5 and meta["openmm"] == info["openmm"] == lj["openmm"]
                  and meta["platform"] == "Reference" and sha(target / "input.json") == meta["input_sha256"]
                  and sha(path) == meta["forces_sha256"], "reference source differs")
            refs[level] = np.load(path, allow_pickle=False)
        mesh_check = assess_force(refs["coarse"], refs["fine"], limits["reference_force_convergence_absolute_kj_mol_nm"],
                                  limits["reference_force_convergence_relative"], topology, work / (arm + "-mesh-failures.jsonl.gz"))
        cloud_mesh = read(cpu / "convergence.json")
        check(cloud_mesh["passed"] and not mesh_check["failed_components"] and cloud_mesh["max_ratio"] ==
              mesh_check["closest_to_limit"]["ratio"], "CPU gate failed or changed on recount")
        energies = reference_energies(meshes["fine"], lj["energies"][arm])
        arrays, reads = [], []
        check(len(raw["reads"]) == 2, "expected two native reads")
        previous_pair, previous_coulomb = 0, 0
        for n, capture in enumerate(raw["reads"], 1):
            path = gpu / f"forces-{n}.f64le"
            force_pin = sha(path)
            check(force_pin + f"  returned/{arm}/forces-{n}.f64le" in log and n == capture["read"], "native read pin differs")
            check(capture["pair"][0] > previous_pair and capture["coulomb"][0] > previous_coulomb and
                  capture["pair"][1:] == capture["coulomb"][1:] == [0, 0], "strict counters did not advance cleanly")
            previous_pair, previous_coulomb = capture["pair"][0], capture["coulomb"][0]
            check(set(capture["energy_terms_kj_mol"]) == set(energies) | {"global"} and capture["energy_terms_kj_mol"]["global"] == 0,
                  "unmatched native energy term")
            native = np.fromfile(path, dtype="<f8").reshape(shape)
            array_check = assess_force(native, refs["fine"], limits["force_component_absolute_kj_mol_nm"],
                                       limits["force_component_relative"], topology, work / f"{arm}-{n}-failures.jsonl.gz")
            arrays.append(native)
            reads.append({**capture, "force_sha256": force_pin, "force_comparison": array_check})
        arms[arm] = dict(inputs=info, hardware=raw["hardware"], meshes=meshes, mesh_check=mesh_check,
                         reference_energy_kj_mol=energies, native_reads=reads,
                         repeated_force_bytes_identical=reads[0]["force_sha256"] == reads[1]["force_sha256"],
                         repeated_max_abs_force_difference=float(abs(arrays[1]-arrays[0]).max()))
    changes = [energy_changes(arms, i) for i in (0, 1)]
    passed = (all(r["force_comparison"]["failed_components"] == 0 for a in arms.values() for r in a["native_reads"])
              and all(t["passed"] for terms in changes for t in terms.values()))
    qualification = ("native CXCR4 reference 41001 step-32 endpoint check" if (pin, restart_pin) == (LEGACY_PIN, RESTART_PIN)
                     else f"native {prep['label']} endpoint check")
    return dict(qualification=qualification, passed=passed,
                force_unit="kJ/mol/nm", energy_unit="kJ/mol", common_energy_origin="physiologic",
                device=device, force_limits=limits, arms=arms, energy_changes_per_read=changes, jobs=jobs,
                native_library_hashes=(gpu_root / "libraries.sha256").read_text().splitlines(),
                compute_estimate_usd=sum(j["estimate_usd"] for j in jobs.values()), qualified_scientific_pilots=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("work", "topology", "output"):
        parser.add_argument(field, type=Path)
    record_options(parser)
    args = parser.parse_args()
    write(args.output, evaluate(args.work, args.topology, *record_arguments(parser, args)))
