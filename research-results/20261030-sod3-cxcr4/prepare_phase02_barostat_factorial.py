#!/usr/bin/env python3
"""Create a temporary source tree for the documented factorial experiment."""
import argparse
import difflib
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
REL = Path('gumol-sim/src/md/synchronized_experimental.rs')


def factorial_source(original):
    def once(text, old, new):
        if text.count(old) != 1:
            raise ValueError('unexpected source anchor: ' + old[:80])
        return text.replace(old, new, 1)
    s = once(original, '    pub position_virial: Matrix3,\n', '    pub position_virial: Matrix3,\n    /// Position impulse for the actual drift (can differ from provisional).\n    pub actual_position_virial: Matrix3,\n')
    s = once(s, '        self.advance(system, None)\n', '        self.advance(system, None, true, false)\n')
    s = once(s, '        self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, false)))\n', '        self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, false)), true, false)\n')
    s = once(s, '        self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, true)))\n', '        self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, true)), true, false)\n')
    s = once(s, '        self.advance(system, Some(ExperimentalThermostat::Csvr(thermostat)))\n', '        self.advance(system, Some(ExperimentalThermostat::Csvr(thermostat)), true, false)\n')
    anchor = '    /// Advance with one experimental Berendsen thermostat application after\n'
    added = '''    /// Isolated factorial diagnostic; never use this research variant in production.
    pub fn step_factorial(
        &mut self,
        system: &mut System,
        include_virial: bool,
        early_scale: bool,
    ) -> Result<ExperimentalSynchronizedStep, String> {
        self.advance(system, None, include_virial, early_scale)
    }

'''
    s = once(s, anchor, added + anchor)
    s = once(s, '''        thermostat: Option<ExperimentalThermostat<'_>>,
    ) -> Result<ExperimentalSynchronizedStep, String> {''', '''        thermostat: Option<ExperimentalThermostat<'_>>,
        include_virial: bool,
        early_scale: bool,
    ) -> Result<ExperimentalSynchronizedStep, String> {''')
    s = once(s, '        let volume = system.volume();\n', '        let saved_for_early = early_scale.then(|| system.clone());\n        let volume = system.volume();\n')
    s = once(s, '        let pressure = (kinetic + physical_virial + 2.0 * position_virial) / volume;\n', '        let pressure = (kinetic + physical_virial + if include_virial { 2.0 * position_virial } else { Matrix3::zero() }) / volume;\n')
    s = once(s, '''        for position in system.particles_mut().position.iter_mut() {
            *position = scale * (*position);
        }
        system.cell.scale_mut(scale);
        system.update_neighbor_list();''', '''        if let Some(saved) = saved_for_early {
            *system = saved;
            self.constraints.save_positions(system);
        }
        for position in system.particles_mut().position.iter_mut() {
            *position = scale * (*position);
        }
        system.cell.scale_mut(scale);
        let actual_position_virial = if early_scale {
            self.half_kick(system)?;
            for (position, velocity) in soa_zip!(system.particles_mut(), [mut position, velocity]) {
                *position += self.timestep * (*velocity);
            }
            self.constraints.constrain_positions(system);
            self.constraints.correct_half_step_velocity(system, self.timestep);
            self.constraints.position_impulse_virial(self.timestep)?
        } else {
            position_virial
        };
        system.update_neighbor_list();''')
    s = once(s, '            position_virial,\n            applied_scale: scale,\n', '            position_virial,\n            actual_position_virial,\n            applied_scale: scale,\n')
    return s


def main():
    p = argparse.ArgumentParser()
    p.add_argument('destination', type=Path)
    p.add_argument('--write-patch', action='store_true')
    args = p.parse_args()
    source = (ROOT/REL).read_text()
    modified = factorial_source(source)
    patch = ''.join(difflib.unified_diff(source.splitlines(True), modified.splitlines(True), fromfile='a/'+str(REL), tofile='b/'+str(REL)))
    if args.write_patch:
        (GATE/'barostat-factorial-experimental.patch').write_text(patch)
    elif (GATE/'barostat-factorial-experimental.patch').read_text() != patch:
        raise ValueError('patch differs from recorded candidate')
    dest = args.destination.resolve()
    if dest.exists():
        raise ValueError('destination exists')
    dest.mkdir(parents=True)
    for name in ('Cargo.toml', 'Cargo.lock', 'README.md', 'build.rs', 'rust-toolchain.toml', 'rustfmt.toml'):
        shutil.copy2(ROOT/name, dest/name)
    for name in ('gumol-core', 'gumol-sim', 'gumol-input', 'gumol-gpu', 'src', 'examples', 'tutorials', 'benches'):
        shutil.copytree(ROOT/name, dest/name, ignore=shutil.ignore_patterns('target', '__pycache__'))
    (dest/REL).write_text(modified)
    shutil.copy2(GATE/'barostat-factorial-example.rs.txt', dest/'examples/phase2_barostat_factorial.rs')
    print(dest)


if __name__ == '__main__':
    main()
