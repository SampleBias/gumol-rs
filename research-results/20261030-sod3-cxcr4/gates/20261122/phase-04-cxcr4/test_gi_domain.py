import os
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

from openmm.app import PDBFile

from audit_gi_domain import audit_assembly, measure, qualify
from audit_models import positions, rows
from build_gi_domain import HERE, assemble, initial_model


class GiDomainTests(unittest.TestCase):
    def test_rebuild_and_readback_of_eight_packaged_models(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "models"
            result = subprocess.run(
                [sys.executable, "-B", str(HERE / "build_gi_domain.py"), str(out)],
                env={**os.environ, "OPENBLAS_NUM_THREADS": "1"}, capture_output=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            for name in ("gi-insert.pdb", "gi-manifest.json"):
                self.assertEqual((out / name).read_bytes(), (HERE / "gi-domain" / name).read_bytes())
            with tarfile.open(HERE / "gi-domain/complexes.tar.xz") as archive:
                files = [m for m in archive.getmembers() if m.isfile()]
                self.assertCountEqual([Path(m.name).name for m in files], [f.name for f in out.glob("CXCR4_*.pdb")])
                for member in files:
                    self.assertEqual(archive.extractfile(member).read(), (out / Path(member.name).name).read_bytes())

    def test_stretched_join_rejected_even_with_complete_sequence(self):
        pdb = (HERE / "gi-domain/gi-insert.pdb").read_text()
        lines = pdb.splitlines()
        index = next(i for i, s in enumerate(lines) if s.startswith("ATOM") and s[21:26] == "C  59" and s[12:16].strip() == "N")
        line = lines[index]
        lines[index] = line[:30] + f"{float(line[30:38])+6:8.3f}" + line[38:]
        scaffold = positions(PDBFile(str(HERE / "scaffold/observed-complex.pdb")))
        sequence = {int(r["pdb_pos"]): r["aa"] for r in rows(HERE / "scaffold/deposition-map.tsv") if r["auth_chain"] == "C"}
        _, donor, _ = initial_model(scaffold, sequence)
        measured = measure("\n".join(lines)+"\n", scaffold, sequence, donor)
        self.assertEqual(measured["added_residues"], 121)
        with self.assertRaisesRegex(ValueError, "peptide_CN"):
            qualify(measured)

    def test_split_chain_in_assembled_model_is_rejected(self):
        patch = (HERE / "gi-domain/gi-insert.pdb").read_text()
        with tarfile.open(HERE / "terminal-models.tar.xz") as archive:
            parent = archive.extractfile("./CXCR4_reference-41001.pdb").read().decode("ascii")
        lines = assemble(parent, patch).splitlines()
        i = next(i for i, line in enumerate(lines) if line.startswith("ATOM") and line[21:26] == "C  59")
        lines.insert(i, "TER")
        with self.assertRaisesRegex(ValueError, "merged chains"):
            audit_assembly(parent, "\n".join(lines)+"\n", patch)


if __name__ == "__main__":
    unittest.main()
