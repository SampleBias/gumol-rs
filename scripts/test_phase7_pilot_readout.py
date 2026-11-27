import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from phase7_pilot_readout import add_loop_profile, pilot_schedule_coverage
from study_attempt import NVT_2FS_PROFILE, PROFILE


ROOT = Path(__file__).resolve().parents[1]
MONITOR = Path(os.environ.get("PHASE7_MONITOR", ROOT / "target/release/examples/study_pilot_monitor"))


def monitor(segments, timestep=2):
    request = {"target_k": 310.15, "timestep_fs": timestep, "segments": segments}
    return subprocess.run([MONITOR], input=json.dumps(request), text=True, capture_output=True)


def segment(path, end):
    with path.open("rb") as stream:
        return {"samples": str(path), "end": end, "sha256": hashlib.file_digest(stream, "sha256").hexdigest()}


def sample(step, kelvin, error=0.0001):
    return (f'{{"step":{step},"time_fs":{step * 2},"temperature_K":{kelvin},'
            f'"volume_A3":32000,"constraint_error":{error}}}\n').encode()


class PilotMonitorTests(unittest.TestCase):
    def test_schedule_requires_the_planned_configuration_and_complete_coverage(self):
        spec = {"profile": NVT_2FS_PROFILE, "ensemble": "nvt", "frame_every": 5000, "total_steps": 500000}
        final = pilot_schedule_coverage(spec, 500000, 100)
        self.assertTrue(final["covers_full_pilot_schedule"])
        self.assertEqual(final["observed_duration_fs"], 1_000_000)
        partial = pilot_schedule_coverage(spec, 495000, 99)
        self.assertTrue(partial["matches_planned_schedule"])
        self.assertFalse(partial["covers_full_pilot_schedule"])
        for overrides, end, frames in [
            ({"total_steps": 10000}, 10000, 2),
            ({"total_steps": 505000}, 505000, 101),
            ({"frame_every": 10000}, 500000, 50),
            ({"profile": PROFILE, "ensemble": "npt", "total_steps": 1000000,
              "frame_every": 10000}, 1000000, 100),
        ]:
            with self.subTest(overrides=overrides):
                coverage = pilot_schedule_coverage({**spec, **overrides}, end, frames)
                self.assertFalse(coverage["matches_planned_schedule"])
                self.assertFalse(coverage["covers_full_pilot_schedule"])
        with self.assertRaisesRegex(ValueError, "frame counts"):
            pilot_schedule_coverage(spec, 500000, 99)

    def test_profile_sections_cover_each_segment_and_accumulate(self):
        native = {"start": 4, "end": 8, "frames": 2, "timing_seconds": {"step_loop": 1.0},
                  "step_loop_profile": {"unattributed_seconds": 0.25, "sections": {
                      "constraint_monitor": {"calls": 4, "seconds": 0.25},
                      "trajectory_write": {"calls": 2, "seconds": 0.5}}}}
        totals = {}
        self.assertEqual(add_loop_profile(native, totals), 0.25)
        self.assertEqual(add_loop_profile(native, totals), 0.25)
        self.assertEqual(totals["trajectory_write"], {"calls": 4, "seconds": 1.0})
        with self.assertRaisesRegex(ValueError, "counts differ"):
            add_loop_profile(dict(native, frames=1), {})
        with self.assertRaisesRegex(ValueError, "do not account"):
            add_loop_profile(dict(native, timing_seconds={"step_loop": 1.5}), {})

    def test_full_ns_across_a_cut_inside_a_temperature_block(self):
        # Off-grid samples are deliberately hot. Only the 1 ps log enters the 50 ps means.
        with tempfile.TemporaryDirectory() as directory:
            previous = 0
            segments = []
            for end in (37501, 500000):
                path = Path(directory) / str(end)
                with path.open("wb") as stream:
                    for step in range(previous + 1, end + 1):
                        kelvin = 999 if step % 500 else (316.15 if step <= 50000 else 315.15)
                        stream.write(sample(step, kelvin))
                segments.append(segment(path, end))
                previous = end
            proc = monitor(segments)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            report = json.loads(proc.stdout)
            self.assertEqual(report["one_ps_samples"], 1000)
            self.assertEqual(report["block_means_K"], [316.15] * 2 + [315.15] * 18)
            self.assertEqual(report["partial_block_samples"], 0)
            self.assertEqual(report["first_temperature_pause_step"], 50000)
            self.assertEqual(report["temperature_disposition"], "pause_for_review")
            self.assertEqual(report["max_relative_constraint_error"], 1e-4)
            prefix = json.loads(monitor(segments[:1]).stdout)
            self.assertEqual(prefix["partial_block_samples"], 25)
            self.assertEqual(prefix["temperature_disposition"], "insufficient_duration")

    def test_log_integrity_clocks_and_numerical_limits(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "samples.jsonl"
            line = sample(1, 310.15)
            for content, end, timestep in [
                (line * 2, 2, 2), (line * 2, 1, 2), (line, 2, 2), (line, 1, 1),
                (sample(1, "null"), 1, 2), (sample(1, "1e400"), 1, 2),
                (sample(1, 0), 1, 2), (sample(1, 310.15, 0.0001001), 1, 2),
                (line.replace(b"32000", b"0"), 1, 2),
            ]:
                with self.subTest(content=content, end=end, timestep=timestep):
                    path.write_bytes(content)
                    proc = monitor([segment(path, end)], timestep)
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertEqual(proc.stdout, "")
            path.write_bytes(line)
            entry = segment(path, 1)
            path.write_bytes(sample(1, 310.16))
            proc = monitor([entry])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("digest", proc.stderr)
