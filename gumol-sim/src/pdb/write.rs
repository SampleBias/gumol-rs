// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::fmt::Write as _;

use super::topology::{BondSource, Structure};
use super::PdbError;

/// Controls for the structure writer.
#[derive(Clone, Copy, Debug)]
pub struct WriteOptions {
    /// Write `CONECT` records even when the bonds came from the residue library.
    pub conect: bool,
}

/// PDB text with residue names, chain ids, and sequence numbers preserved.
pub fn write_pdb(structure: &Structure, options: WriteOptions) -> Result<String, PdbError> {
    let mut text = String::new();
    if !structure.system.cell.is_infinite() {
        let lengths = structure.system.cell.lengths();
        let _ = writeln!(
            text,
            "CRYST1{a:9.3}{b:9.3}{c:9.3}{alpha:7.2}{beta:7.2}{gamma:7.2} P 1",
            a = lengths[0],
            b = lengths[1],
            c = lengths[2],
            alpha = structure.system.cell.alpha(),
            beta = structure.system.cell.beta(),
            gamma = structure.system.cell.gamma(),
        );
    }
    let mut serial_of = vec![0_i32; structure.system.size()];
    let mut serial = 1_i32;
    let mut previous_chain: Option<&str> = None;
    for residue in &structure.topology.residues {
        if previous_chain.is_some_and(|chain| chain != residue.chain) {
            text.push_str("TER\n");
        }
        previous_chain = Some(residue.chain.as_str());
        for atom in &residue.atoms {
            if serial > 99_999 {
                return Err(PdbError::new("PDB serial numbers stop at 99999"));
            }
            serial_of[atom.system_index] = serial;
            let position = structure.system.particles().position[atom.system_index];
            text.push_str(&atom_line(
                serial,
                &atom.name,
                &atom.alt_loc,
                &residue.name,
                &residue.chain,
                residue.sequence,
                &residue.insertion,
                position[0],
                position[1],
                position[2],
                atom.occupancy,
                atom.b_factor,
                &atom.element,
            ));
            if let Some(column) =
                formal_charge_column(structure.system.particles().charge[atom.system_index])
            {
                text.push_str(&column);
            }
            text.push('\n');
            serial += 1;
        }
    }
    if previous_chain.is_some() {
        text.push_str("TER\n");
    }
    if options.conect || structure.topology.bond_source == BondSource::Conect {
        let mut links = structure.topology.bonds.clone();
        links.sort_unstable();
        let mut grouped: Vec<(i32, Vec<i32>)> = Vec::new();
        for (left, right) in links {
            let origin = serial_of[left];
            let other = serial_of[right];
            if let Some(row) = grouped.iter_mut().find(|row| row.0 == origin) {
                row.1.push(other);
            } else {
                grouped.push((origin, vec![other]));
            }
            if let Some(row) = grouped.iter_mut().find(|row| row.0 == other) {
                row.1.push(origin);
            } else {
                grouped.push((other, vec![origin]));
            }
        }
        grouped.sort_by_key(|row| row.0);
        for (origin, partners) in grouped {
            for chunk in partners.chunks(4) {
                let mut line = format!("CONECT{origin:5}");
                for partner in chunk {
                    let _ = write!(line, "{partner:5}");
                }
                text.push_str(&line);
                text.push('\n');
            }
        }
    }
    text.push_str("END\n");
    Ok(text)
}

/// Sidecar listing chains, gaps, dropped altLocs, and the bond source.
pub fn topology_sidecar(structure: &Structure) -> String {
    let chains = structure
        .summary()
        .chains
        .iter()
        .map(|chain| super::json_string(chain))
        .collect::<Vec<_>>()
        .join(",");
    let gaps = structure
        .topology
        .gaps
        .iter()
        .map(|gap| {
            format!(
                "{{\"chain\":{},\"left_sequence\":{},\"right_sequence\":{}}}",
                super::json_string(&gap.chain),
                gap.left_sequence,
                gap.right_sequence
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{{\"chains\":[{chains}],\"gaps\":[{gaps}],\"alt_loc_dropped\":{dropped},\"bond_source\":{source}}}",
        dropped = structure.topology.alt_loc_dropped,
        source = super::json_string(structure.topology.bond_source.as_str()),
    )
}

#[allow(clippy::too_many_arguments)]
fn atom_line(
    serial: i32,
    name: &str,
    alt_loc: &str,
    residue: &str,
    chain: &str,
    sequence: i32,
    insertion: &str,
    x: f64,
    y: f64,
    z: f64,
    occupancy: f64,
    b_factor: f64,
    element: &str,
) -> String {
    let name = format!("{name:<4}");
    let name = name.chars().take(4).collect::<String>();
    let alt = alt_or_blank(alt_loc);
    let residue = format!("{residue:<3}");
    let residue = residue.chars().take(3).collect::<String>();
    let chain = chain.chars().next().unwrap_or(' ');
    let insertion = insertion.chars().next().unwrap_or(' ');
    let element = if element.chars().count() >= 2 {
        element.chars().take(2).collect::<String>()
    } else {
        format!(" {element}")
    };
    format!(
        "ATOM  {serial:5} {name}{alt}{residue} {chain}{sequence:4}{insertion}   {x:8.3}{y:8.3}{z:8.3}{occupancy:6.2}{b_factor:6.2}          {element}"
    )
}

fn alt_or_blank(alt_loc: &str) -> char {
    alt_loc.chars().next().unwrap_or(' ')
}

/// PDB columns 79–80. Only a non-zero integer whose magnitude fits in one digit
/// has a column. Zero stays blank so an uncharged file matches the previous writer.
fn formal_charge_column(charge: f64) -> Option<String> {
    if !charge.is_finite() {
        return None;
    }
    let rounded = charge.round();
    if (charge - rounded).abs() > 1.0e-6 {
        return None;
    }
    let magnitude = rounded as i32;
    if magnitude == 0 || magnitude.abs() > 9 {
        return None;
    }
    let sign = if magnitude > 0 { '+' } else { '-' };
    Some(format!("{}{sign}", magnitude.abs()))
}
