"""Prepare water and Asp127 geometry alternatives for the chain A SOD3 small cluster."""

from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np

import audit_sequence_panel as source
from build_common_core import xyz
from build_site_coordinates import deposited_sites

DATA = Path(__file__).resolve().parent / "metal-cluster"
PINS = {"reduced-small.pdb": "344628c6688b2c8a56c720d30431aad157f798a75394964f4eafeae8507dcc26",
        "water-starts.json": "b4abad918f5c76b47e1198e13e4e968abf7998838b39c427dbe6ccfc811e9943"}
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "Cu": 29, "Zn": 30}
STATES = ("oxidized", "reduced")
STARTS = ("crystal", "balanced")
BOHR_A = 0.529177210544


def read_input(name):
    data = (DATA / name).read_bytes()
    if source.sha(data) != PINS[name]:
        raise ValueError(f"cluster input checksum mismatch for {name}")
    return data.decode("ascii")


@dataclass
class Cluster:
    state: str
    water: bool
    start: str
    labels: tuple
    elements: tuple
    coords: np.ndarray  # angstrom

    @property
    def unpaired(self):
        return int(self.state == "oxidized")

    @property
    def movable(self):
        return np.array([label.split(".")[1] not in {"CH3", "CB"} for label in self.labels])

    def distances(self, coords):
        donors = {"225.CU": ["96.ND1", "98.NE2", "113.NE2", "163.NE2", "226.ZN"],
                  "226.ZN": ["113.ND1", "121.ND1", "124.ND1", "127.OD1", "127.OD2"]}
        if self.water:
            donors["225.CU"].append("2128.O")
            donors["226.ZN"].append("2128.O")
        return {f"{metal}/{a}": float(np.linalg.norm(coords[self.labels.index(metal)] - coords[self.labels.index(a)]))
                for metal, atoms in donors.items() for a in atoms}


def balance_asp(coords, labels):
    """Rotate just the carboxylate about CB–CG to its nearest equal-distance orientation."""
    cb, cg, o1, o2, zn = (coords[labels.index(k)] for k in ("127.CB", "127.CG", "127.OD1", "127.OD2", "226.ZN"))
    axis = (cg - cb) / np.linalg.norm(cg - cb)
    left, right, metal = o1 - cg, o2 - cg, zn - cg
    delta = left - right
    parallel = np.dot(delta, axis) * axis
    a, b = np.dot(metal, delta - parallel), np.dot(metal, np.cross(axis, delta))
    ratio = ((np.dot(left, left) - np.dot(right, right)) / 2 - np.dot(metal, parallel)) / math.hypot(a, b)
    if abs(ratio) > 1:
        raise ValueError("equal Zn–O distances unreachable by rotating the carboxylate")
    phase, offset = math.atan2(b, a), math.acos(ratio)
    theta = min((math.remainder(phase + sign * offset, 2 * math.pi) for sign in (-1, 1)), key=abs)
    for name in ("127.OD1", "127.OD2"):
        i = labels.index(name)
        v = coords[i] - cg
        coords[i] = cg + v * math.cos(theta) + np.cross(axis, v) * math.sin(theta) + axis * np.dot(axis, v) * (1-math.cos(theta))


def prepare(state, water=False, start="crystal"):
    if state not in STATES or start not in STARTS:
        raise ValueError("unknown redox state or Asp127 start")
    labels, elements, points = [], [], []
    metals, waters = deposited_sites()["A"]
    copper = metals["Cu-B" if state == "oxidized" else "Cu-A"]
    for row in read_input("reduced-small.pdb").splitlines():
        if not row.startswith(("ATOM  ", "HETATM")):
            continue
        atom = row[12:16].strip()
        label = f"{int(row[22:26])}.{atom}"
        if state == "oxidized" and label == "113.HE2":
            continue
        labels.append(label)
        elements.append(atom.title() if atom in ("CU", "ZN") else atom[0])
        points.append(xyz(copper if label == "225.CU" else row))
    if water:
        water_xyz = json.loads(read_input("water-starts.json"))[state]["xyz_A"]
        deposited = next(s for s in waters if int(s[22:26]) == 2128)
        if not np.array_equal(water_xyz["O"], xyz(deposited)):
            raise ValueError("water oxygen disagrees with 2JLP")
        for atom in ("O", "H1", "H2"):
            labels.append(f"2128.{atom}")
            elements.append(atom[0])
            points.append(water_xyz[atom])
    coords = np.array(points)
    if start == "balanced":
        balance_asp(coords, labels)
    result = Cluster(state, water, start, tuple(labels), tuple(elements), coords)
    electrons = sum(Z[elem] for elem in elements) - 2
    if (len(set(labels)) != len(labels) or sum(~result.movable) != 14
            or electrons != 408 - result.unpaired + 10 * water):
        raise ValueError("unexpected cluster composition or anchor count")
    return result


def read_geometry(path):
    data = path.read_bytes()
    record = json.loads(data)
    model = prepare(record["state"], record["water"], record["start"])
    if (record["input_sha256"] != PINS or list(model.labels) != record["labels"] or list(model.elements) != record["elements"]
            or record["formal_charge"] != 2 or record["unpaired"] != model.unpaired):
        raise ValueError("inconsistent cluster identities or electron sector")
    coords = np.array(record["final_xyz_A"])
    if (coords.shape != model.coords.shape or not np.isfinite(coords).all()
            or not np.allclose(coords[~model.movable], model.coords[~model.movable], rtol=0, atol=1.e-9)):
        raise ValueError("invalid coordinates or moved anchors")
    return model, coords, source.sha(data)
