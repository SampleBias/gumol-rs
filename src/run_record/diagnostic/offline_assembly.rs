// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Strict assembly policy parsing and topology-derived offline provenance.

use std::collections::BTreeSet;
use std::fmt;

use gumol_core::System;
use gumol_sim::analysis::{AnchoredAssembly, AssemblyLink, ResolvedAnalysis, ResolvedScalar};
use serde::de::{self, SeqAccess, Visitor};
use serde::{Deserialize, Deserializer};
use serde_json::{json, Value as Json};

use super::err;

const MAX_MEMBERS: usize = 128;
const MAX_LINKS: usize = 512;

#[derive(Debug)]
struct BoundedVec<T, const LIMIT: usize>(Vec<T>);

impl<'de, T: Deserialize<'de>, const LIMIT: usize> Deserialize<'de> for BoundedVec<T, LIMIT> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct BoundedVisitor<T, const LIMIT: usize>(std::marker::PhantomData<T>);
        impl<'de, T: Deserialize<'de>, const LIMIT: usize> Visitor<'de> for BoundedVisitor<T, LIMIT> {
            type Value = BoundedVec<T, LIMIT>;

            fn expecting(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                write!(formatter, "an array containing at most {LIMIT} items")
            }

            fn visit_seq<A: SeqAccess<'de>>(
                self,
                mut sequence: A,
            ) -> Result<Self::Value, A::Error> {
                let mut values = Vec::new();
                while let Some(value) = sequence.next_element()? {
                    if values.len() >= LIMIT {
                        return Err(de::Error::custom(format!("array exceeds {LIMIT} items")));
                    }
                    values.push(value);
                }
                Ok(BoundedVec(values))
            }
        }
        deserializer.deserialize_seq(BoundedVisitor::<T, LIMIT>(std::marker::PhantomData))
    }
}

#[derive(Deserialize, Debug)]
#[serde(deny_unknown_fields)]
struct InputLink {
    first_atom: usize,
    second_atom: usize,
    max_distance_angstrom_bits: String,
}

#[derive(Deserialize, Debug)]
#[serde(deny_unknown_fields)]
struct InputPolicy {
    policy_schema_version: u64,
    root_atom: usize,
    member_representative_atoms: BoundedVec<usize, MAX_MEMBERS>,
    max_bond_angstrom_bits: String,
    links: BoundedVec<InputLink, MAX_LINKS>,
}

fn decode_bound(encoded: &str) -> Result<f64, String> {
    if encoded.len() != 16
        || !encoded.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    {
        return Err("assembly bound must be 16 lowercase hexadecimal binary64 digits".into());
    }
    let value = f64::from_bits(u64::from_str_radix(encoded, 16).map_err(err)?);
    if !value.is_finite() || value <= 0.0 {
        return Err("assembly bound must be finite and positive".into());
    }
    Ok(value)
}

pub(super) struct PreparedAssembly {
    pub policy: AnchoredAssembly,
    pub metadata: Json,
    pub root_atom: usize,
    pub component_count: usize,
}

pub(super) fn prepare(
    bytes: &[u8],
    system: &System,
    resolved: &ResolvedAnalysis,
) -> Result<PreparedAssembly, String> {
    let input: InputPolicy = serde_json::from_slice(bytes).map_err(err)?;
    if input.policy_schema_version != 1 {
        return Err("unsupported assembly policy version".into());
    }
    let members = input.member_representative_atoms.0;
    if !(2..=MAX_MEMBERS).contains(&members.len()) || input.links.0.is_empty() {
        return Err("assembly requires at least two members and one link".into());
    }
    if system.size() > 128
        || input.root_atom >= system.size()
        || members.iter().any(|&i| i >= system.size())
    {
        return Err("assembly atom index is outside the supported system".into());
    }
    let max_bond = decode_bound(&input.max_bond_angstrom_bits)?;
    let mut links = Vec::new();
    for link in input.links.0 {
        let distance = decode_bound(&link.max_distance_angstrom_bits)?;
        let (first_atom, second_atom) = if link.first_atom <= link.second_atom {
            (link.first_atom, link.second_atom)
        } else {
            (link.second_atom, link.first_atom)
        };
        links.push(AssemblyLink {
            first_atom,
            second_atom,
            max_distance: distance,
        });
    }
    links.sort_by_key(|link| (link.first_atom, link.second_atom));
    if links.windows(2).any(|pair| {
        pair[0].first_atom == pair[1].first_atom && pair[0].second_atom == pair[1].second_atom
    }) {
        return Err("assembly policy contains duplicate links".into());
    }
    let policy =
        AnchoredAssembly::new(system, input.root_atom, &members, &links, max_bond).map_err(err)?;
    let member_ids: BTreeSet<_> = members.iter().map(|&atom| system.molecule_id(atom)).collect();
    let mut selected_ids = BTreeSet::new();
    for scalar in &resolved.scalars {
        let indices = match scalar {
            ResolvedScalar::Rmsd { indices, .. } | ResolvedScalar::Rg { indices, .. } => indices,
            _ => return Err("assembly mode supports RMSD, RMSF and Rg only".into()),
        };
        selected_ids.extend(indices.iter().map(|&atom| system.molecule_id(atom)));
    }
    for fluctuation in &resolved.fluctuations {
        selected_ids.extend(fluctuation.indices.iter().map(|&atom| system.molecule_id(atom)));
    }
    if selected_ids != member_ids {
        return Err("assembly selections must cover exactly the declared member molecules".into());
    }
    let mut resolved_members = Vec::new();
    for &representative in &members {
        let id = system.molecule_id(representative);
        let molecule = system.molecule(id);
        let atoms: Vec<_> = molecule.indexes().collect();
        let mut bonds: Vec<_> = molecule
            .bonds()
            .iter()
            .map(|bond| {
                let (i, j) = (bond.i(), bond.j());
                [i.min(j), i.max(j)]
            })
            .collect();
        bonds.sort_unstable();
        resolved_members.push((id, json!({"representative_atom":representative,"molecule_id":id,"atom_indices":atoms,"bond_pairs":bonds})));
    }
    resolved_members.sort_by_key(|member| member.0);
    let member_records: Vec<_> = resolved_members.into_iter().map(|(_, member)| member).collect();
    let link_records: Vec<_> = links.iter().map(|link| json!({"first_atom":link.first_atom,"second_atom":link.second_atom,"max_distance_angstrom_bits":format!("{:016x}", link.max_distance.to_bits())})).collect();
    let metadata = json!({"version":1,"method":"bonded-components-explicit-link-graph-per-frame",
        "cell":"fixed-orthorhombic","max_bond_angstrom_bits":format!("{:016x}", max_bond.to_bits()),
        "root_atom":input.root_atom,"root_molecule_id":system.molecule_id(input.root_atom),
        "members":member_records,"links":link_records});
    Ok(PreparedAssembly {
        policy,
        metadata,
        root_atom: input.root_atom,
        component_count: members.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, UnitCell};
    use std::collections::BTreeMap;

    fn fixture() -> (System, ResolvedAnalysis) {
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        for x in [0.0, 2.0] {
            let mut molecule = Molecule::new(Particle::with_position("C", [x, 0.0, 0.0].into()));
            molecule.add_particle_bonded_to(
                0,
                Particle::with_position("C", [x + 0.8, 0.0, 0.0].into()),
            );
            system.add_molecule(molecule);
        }
        let resolved = ResolvedAnalysis {
            selections: BTreeMap::new(),
            scalars: vec![ResolvedScalar::Rg {
                name: "rg".into(),
                indices: vec![0, 2],
            }],
            fluctuations: vec![],
        };
        (system, resolved)
    }

    fn valid() -> String {
        r#"{"policy_schema_version":1,"root_atom":1,"member_representative_atoms":[2,0],"max_bond_angstrom_bits":"4000000000000000","links":[{"first_atom":2,"second_atom":0,"max_distance_angstrom_bits":"4008000000000000"}]}"#.into()
    }

    #[test]
    fn resolves_canonical_topology_and_subset_selections() {
        let (system, resolved) = fixture();
        let policy = prepare(valid().as_bytes(), &system, &resolved).unwrap();
        assert_eq!(policy.root_atom, 1);
        assert_eq!(policy.component_count, 2);
        assert_eq!(policy.metadata["root_molecule_id"], 0);
        assert_eq!(policy.metadata["members"][0]["atom_indices"], json!([0, 1]));
        assert_eq!(policy.metadata["members"][1]["bond_pairs"], json!([[2, 3]]));
        assert_eq!(
            policy.metadata["links"][0],
            json!({"first_atom":0,"second_atom":2,"max_distance_angstrom_bits":"4008000000000000"})
        );
        assert!(policy.policy.coordinates(&system).is_ok());
    }

    #[test]
    fn rejects_malformed_duplicates_invalid_bounds_and_missing_members() {
        let (system, resolved) = fixture();
        for text in [
            valid().replace("\"root_atom\":1", "\"root_atom\":1,\"root_atom\":1"),
            valid().replace("\"first_atom\":2", "\"first_atom\":2,\"first_atom\":2"),
            valid().replace("\"root_atom\":1", "\"root_atom\":1,\"unknown\":0"),
            valid().replace("\"policy_schema_version\":1", "\"policy_schema_version\":2"),
            valid().replace("4000000000000000", "8000000000000000"),
            valid().replace("4000000000000000", "7ff0000000000000"),
            valid().replace("4000000000000000", "400000000000000A"),
            valid().replace("\"root_atom\":1", "\"root_atom\":128"),
            valid().replace("[2,0]", "[0,1]"),
        ] {
            assert!(prepare(text.as_bytes(), &system, &resolved).is_err(), "{text}");
        }
        let mut incomplete = resolved.clone();
        incomplete.scalars = vec![ResolvedScalar::Rg {
            name: "rg".into(),
            indices: vec![0],
        }];
        assert!(prepare(valid().as_bytes(), &system, &incomplete).is_err());
        let mut triclinic = system.clone();
        triclinic.cell = UnitCell::triclinic(30.0, 30.0, 30.0, 80.0, 90.0, 90.0);
        assert!(prepare(valid().as_bytes(), &triclinic, &resolved).is_err());
        let mut policy: Json = serde_json::from_str(&valid()).unwrap();
        policy["member_representative_atoms"] = json!(vec![0; 129]);
        assert!(prepare(serde_json::to_string(&policy).unwrap().as_bytes(), &system, &resolved)
            .is_err());
        policy = serde_json::from_str(&valid()).unwrap();
        policy["links"] = json!(vec![
            json!({"first_atom":0,"second_atom":2,"max_distance_angstrom_bits":"4008000000000000"});
            513
        ]);
        assert!(prepare(serde_json::to_string(&policy).unwrap().as_bytes(), &system, &resolved)
            .is_err());
    }

    #[test]
    fn parsed_cycle_is_checked_at_frame_time() {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        for x in [0.0, 8.0, 16.0] {
            let mut molecule = Molecule::new(Particle::with_position("C", [x, 0.0, 0.0].into()));
            molecule.add_particle_bonded_to(
                0,
                Particle::with_position("C", [x + 0.5, 0.0, 0.0].into()),
            );
            system.add_molecule(molecule);
        }
        let resolved = ResolvedAnalysis {
            selections: BTreeMap::new(),
            scalars: vec![ResolvedScalar::Rg {
                name: "rg".into(),
                indices: vec![0, 2, 4],
            }],
            fluctuations: vec![],
        };
        let policy = json!({"policy_schema_version":1,"root_atom":0,"member_representative_atoms":[0,2,4],
            "max_bond_angstrom_bits":"4000000000000000",
            "links":[{"first_atom":0,"second_atom":2,"max_distance_angstrom_bits":"4022000000000000"},
                {"first_atom":2,"second_atom":4,"max_distance_angstrom_bits":"4022000000000000"},
                {"first_atom":0,"second_atom":4,"max_distance_angstrom_bits":"4022000000000000"}]});
        let prepared =
            prepare(serde_json::to_string(&policy).unwrap().as_bytes(), &system, &resolved)
                .unwrap();
        assert!(prepared.policy.coordinates(&system).unwrap_err().to_string().contains("cycle"));
    }
}
