"""Resolve a Phase 6 screen cell and its assigned streams in a pinned study design."""
import csv
from pathlib import Path

from study_attempt import digest, require

DOCS = Path(__file__).resolve().parents[1] / "docs/study-readiness"
LEGACY = "phase6-v1"
MANUSCRIPT = "manuscript-v1"
MATRIX = DOCS / "study-matrix-v0.1.csv"
MATRIX_PIN = "80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0"
MANUSCRIPT_PIN = "b9291cdf2b5e8727dbf083aa9318e6cb8f1f9dac3e96d8e3ffc113b219fd0c9d"
DESIGNS = {LEGACY: (MATRIX, MATRIX_PIN), MANUSCRIPT: (DOCS / "manuscript-matrix-v1.csv", MANUSCRIPT_PIN)}
CANDIDATES = {"SOD3": "C195S", "CXCR4": "E343K"}
CELL_FIELDS = ("protein", "construct", "temperature_K", "replicate")


def design_option(parser):
    parser.add_argument("--design", choices=DESIGNS, default=LEGACY, help="pinned study design (default: phase6-v1)")


def screen_rows(design):
    path, pin = DESIGNS[design]
    raw = path.read_bytes()
    require(digest(raw) == pin, "screen matrix digest differs")
    rows = {}
    for row in csv.DictReader(raw.decode("ascii").splitlines()):
        if row["stage"] == "screen":
            key = (row["protein"], row["construct"], row["temperature_K"], int(row["replicate"]))
            rows[key] = row
    return rows


def screen_streams(cell, design=LEGACY):
    require(set(cell) == set(CELL_FIELDS) and type(cell["replicate"]) is int, "invalid screen identity")
    key = tuple(cell[k] for k in CELL_FIELDS)
    rows = screen_rows(design)
    require(key in rows, "unknown screen cell")
    return {k: int(rows[key][k]) for k in ("velocity_seed", "thermostat_seed")}


def check_assignment(record, cell, design):
    require(record.get("matrix_sha256") == DESIGNS[design][1], "screen matrix differs from selected design")
    for key, expected in screen_streams(cell, design).items():
        require(type(record.get(key)) is int and record[key] == expected, "random stream differs from the screen matrix")
