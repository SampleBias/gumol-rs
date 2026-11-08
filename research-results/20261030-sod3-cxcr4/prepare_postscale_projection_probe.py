#!/usr/bin/env python3
"""Prepare a temporary synchronized-barostat post-scaling projection probe."""
import argparse
import difflib
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
REL = Path('gumol-sim/src/md/synchronized_experimental.rs')
TEMPLATE = GATE/'barostat-factorial-multicell-example.rs.txt'


def once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f'expected one source anchor: {old[:80]}')
    return source.replace(old, new, 1)


def candidate(source):
    calls = [
        ('self.advance(system, None)', 'self.advance(system, None, false)'),
        ('self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, false)))',
         'self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, false)), false)'),
        ('self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, true)))',
         'self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, true)), false)'),
        ('self.advance(system, Some(ExperimentalThermostat::Csvr(thermostat)))',
         'self.advance(system, Some(ExperimentalThermostat::Csvr(thermostat)), false)'),
    ]
    for old, new in calls:
        source = once(source, old, new)
    anchor = '    /// Advance with one experimental Berendsen thermostat application after\n'
    method = '''    /// Isolated ordering experiment; not a production pressure convention.
    pub fn step_postscale_probe(&mut self, system: &mut System, project: bool) -> Result<ExperimentalSynchronizedStep, String> {
        self.advance(system, None, project)
    }

'''
    source = once(source, anchor, method + anchor)
    source = once(source, "        thermostat: Option<ExperimentalThermostat<'_>>,\n    ) -> Result<ExperimentalSynchronizedStep, String> {",
                  "        thermostat: Option<ExperimentalThermostat<'_>>,\n        project_after_scale: bool,\n    ) -> Result<ExperimentalSynchronizedStep, String> {")
    old = '''        for position in system.particles_mut().position.iter_mut() {
            *position = scale * (*position);
        }
        system.cell.scale_mut(scale);
        system.update_neighbor_list();'''
    new = '''        if project_after_scale {
            self.constraints.save_positions(system);
        }
        for position in system.particles_mut().position.iter_mut() {
            *position = scale * (*position);
        }
        system.cell.scale_mut(scale);
        if project_after_scale {
            self.constraints.constrain_positions(system);
        }
        system.update_neighbor_list();'''
    return once(source, old, new)


def example(source):
    source = once(source, 'assert_eq!(args.len(), 5, "expected fixture, timestep, on/off, early/late");',
                  'assert_eq!(args.len(), 4, "expected fixture, timestep, baseline/projected");')
    start = source.index('    let include_virial = match args[3]')
    end = source.index('    let dt: f64 = ', start)
    source = source[:start] + '    let project = match args[3].as_str() { "baseline" => false, "projected" => true, _ => panic!("probe mode") };\n' + source[end:]
    source = once(source, 'prototype.step_factorial(&mut system, include_virial, early_scale)',
                  'prototype.step_postscale_probe(&mut system, project)')
    source = once(source, '        frame["actual_position_virial_kj_mol"] = json!(tensor(diagnostic.actual_position_virial, Some("kJ/mol")));\n', '')
    source = once(source, '"virial": args[3], "order": args[4]', '"mode": args[3]')
    return source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    dest = args.destination.resolve()
    if dest.exists():
        raise FileExistsError('destination exists')
    original = (ROOT/REL).read_text()
    modified = candidate(original)
    program = example(TEMPLATE.read_text())
    patch = ''.join(difflib.unified_diff(original.splitlines(True), modified.splitlines(True),
                                         fromfile='a/'+str(REL), tofile='b/'+str(REL)))
    for path, content in ((GATE/'postscale-projection-experimental.patch', patch),
                          (GATE/'postscale-projection-example.rs.txt', program)):
        if path.exists() and path.read_text() != content:
            raise ValueError(f'existing probe differs: {path}')
        if not path.exists():
            path.write_text(content)
    dest.mkdir(parents=True)
    for name in ('Cargo.toml', 'Cargo.lock', 'README.md', 'build.rs', 'rust-toolchain.toml', 'rustfmt.toml'):
        shutil.copy2(ROOT/name, dest/name)
    for name in ('gumol-core', 'gumol-sim', 'gumol-input', 'gumol-gpu', 'src', 'examples', 'tutorials', 'benches'):
        shutil.copytree(ROOT/name, dest/name, ignore=shutil.ignore_patterns('target', '__pycache__'))
    (dest/REL).write_text(modified)
    (dest/'examples/phase2_postscale_projection.rs').write_text(program)
    print(dest)


if __name__ == '__main__':
    main()
