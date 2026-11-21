#!/usr/bin/env python3
"""Place a core-fucosylated, disialylated biantennary coordinate alternative on SOD3 Asn89."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from build_common_core import backbone_frame, residues, xyz
from build_intact_panel import PANEL
from build_model_targets import ROLES

HERE = Path(__file__).resolve().parent
PINS = {"3c2s": "fb1bbe2b68aed79d1aedcd977e4cc30ca57469bfa9fb34522f49f56e946e5476",
        "4q6y": "10b4e95d02df85a97a1ce28cd10b5d9b3553934bf512d6534ac9885e19c1f841"}
# Each tuple is an acceptor atom and a donor anomeric carbon. Index 0 is protein Asn.
LINKS = [(0,"ND2",1,"C1"), (1,"O4",2,"C1"), (1,"O6",9,"C1"), (2,"O4",3,"C1"),
         (3,"O6",4,"C1"), (3,"O3",7,"C1"), (4,"O2",5,"C1"), (5,"O4",6,"C1"),
         (7,"O2",8,"C1"), (8,"O4",10,"C1"), (6,"O6",11,"C2"), (10,"O6",12,"C2")]
SCREEN = 2.20


def donor(code):
    data = (HERE/"sources"/f"{code}-glycan-fragment.pdb").read_bytes()
    if sha(data) != PINS[code]:
        raise ValueError(f"glycan fragment checksum mismatch for {code}")
    groups, connections = {}, {}
    for line in data.decode("ascii").splitlines():
        if line.startswith("CONECT"):
            atom, *others = map(int,line[6:].split())
            connections[atom] = set(others)
        if line.startswith(("ATOM  ", "HETATM")):
            group = groups.setdefault(int(line[22:26]), {})
            atom = line[12:16].strip()
            if atom in group or line[16] != " ":
                raise ValueError("ambiguous glycan source atom")
            group[atom] = line
    return groups, connections


def transform(source, target, names):
    origin, axes = backbone_frame(source, names)
    destination, other_axes = backbone_frame(target, names)
    return lambda coords: (coords-origin) @ axes @ other_axes.T + destination


def sialic_attachment(gal, sia):
    c = xyz(sia["C2"])
    inward = np.array([xyz(sia[k])-c for k in ("C1","C3","O6")])
    missing = -(inward/np.linalg.norm(inward,axis=1)[:,None]).sum(axis=0)
    missing /= np.linalg.norm(missing)
    oxygen = xyz(gal["O6"])
    observed = (oxygen-c)/np.linalg.norm(oxygen-c)
    # Orient the missing tetrahedral substituent toward the glycosidic oxygen.
    axis = np.cross(missing,observed)
    correction = np.degrees(np.arctan2(np.linalg.norm(axis),np.dot(missing,observed)))
    points = np.array([xyz(line) for line in sia.values()])
    return rotation(points,c,axis,correction) + oxygen - 1.45*observed - c


def template():
    (core, core_bonds), (tip, tip_bonds) = donor("3c2s"), donor("4q6y")
    bonds = []
    labels, lines, coords = [], [], []
    for i in range(1,13):
        if i <= 9:
            atoms = core[i]
            points = np.array([xyz(line) for line in atoms.values()])
        elif i == 10:
            atoms = core[6]
            points = transform(core[5],core[8],("C4","O4","C3"))([xyz(line) for line in atoms.values()])
        else:
            atoms = tip[7]
            points = transform(tip[6],core[6],("C6","O6","C5"))(sialic_attachment(tip[6],atoms))
            if i == 12:
                points = transform(core[5],core[8],("C4","O4","C3"))(points)
        graph = core_bonds if i <= 10 else tip_bonds
        ids = {int(row[6:11]):atom for atom,row in atoms.items()}
        internal = [(i,ids[a],ids[b]) for a in ids for b in graph[a] if a < b and b in ids]
        if len(internal) != len(atoms):
            raise ValueError("each sugar must have a complete single-ring connectivity graph")
        bonds.extend(internal)
        labels.extend((i,atom) for atom in atoms)
        lines.extend(atoms.values())
        coords.extend(points)
    return core[297], labels, lines, np.array(coords), bonds


def rotation(points, origin, axis, degrees):
    delta = points - origin
    u = axis/np.linalg.norm(axis)
    theta = np.radians(degrees)
    return origin + delta*np.cos(theta) + np.cross(u,delta)*np.sin(theta) + np.outer(delta @ u,u)*(1-np.cos(theta))


def internal_distances(labels, points):
    numbers = np.array([i for i,_ in labels])
    sep = np.linalg.norm(points[:,None] - points[None,:], axis=-1)
    allowed = numbers[:,None] != numbers[None,:]
    lengths = []
    for first,a,second,b in LINKS[1:]:
        i,j = labels.index((first,a)),labels.index((second,b))
        allowed[i,j] = allowed[j,i] = False
        lengths.append(float(sep[i,j]))
    if min(lengths) < 1.25 or max(lengths) > 1.60:
        raise ValueError("glycosidic bond length outside the coordinate screen")
    i,j = np.unravel_index(np.where(allowed,sep,np.inf).argmin(), sep.shape)
    return {"internal_link_lengths_A": lengths, "closest_nonlinked_interresidue_pair": [labels[i],labels[j]],
            "closest_nonlinked_interresidue_A": float(sep[i,j])}


def settle_tips(labels, coords):
    # Rotate each terminal Neu5Ac only around its O6–C2 linkage.
    values = (0,-15,15,-30,30,-45,45,-60,60,-90,90,-120,120,180)
    for first,second in sorted(product(values,repeat=2), key=lambda t:sum(abs(v) for v in t)):
        points = coords.copy()
        for gal,sia,angle in ((6,11,first),(10,12,second)):
            idx = [j for j,k in enumerate(labels) if k[0] == sia]
            origin = coords[labels.index((gal,"O6"))]
            axis = coords[labels.index((sia,"C2"))]-origin
            points[idx] = rotation(coords[idx],origin,axis,angle)
        metrics = internal_distances(labels,points)
        if metrics["closest_nonlinked_interresidue_A"] >= SCREEN:
            metrics["terminal_O6_C2_rotations_deg"] = [first,second]
            return points, metrics
    raise ValueError("no sterically accepted terminal sialic-acid orientation")


def place_site(asn, labels, glycan, donor_asn, surroundings):
    nd, cg, od, cb, ca = (xyz(asn[a]) for a in ("ND2","CG","OD1","CB","CA"))
    p = transform(donor_asn, asn, ("CG","ND2","OD1"))(glycan)
    c1 = labels.index((1,"C1"))
    # Only atoms initially within reach of this glycan can contact it after rigid rotations.
    reach = np.linalg.norm(p-ca,axis=1).max()+2*np.linalg.norm(nd-ca)+SCREEN
    local = surroundings[np.linalg.norm(surroundings-ca,axis=1)<reach]
    # Exempt the direct ND2–C1 bond and include every other inter-residue atom pair.
    self_atoms = np.array([xyz(asn[a]) for a in ("N","CA","C","O","CB")])
    rotamers = sorted(product((0,-30,30,-60,60,-90,90,-120,120,180), repeat=2),
                      key=lambda a: (sum(abs(v) for v in a),a))
    for d1,d2 in rotamers:
        side = np.vstack((cg,od,nd,p))
        side[1:] = rotation(side[1:],cg,cg-cb,d2)
        side = rotation(side,cb,cb-ca,d1)
        for twist in (0,-15,15,-30,30,-45,45):
            sugar = rotation(side[3:],side[2],side[3+c1]-side[2],twist).round(3)
            attachment = side[:3].round(3)
            with_attachment = np.linalg.norm(sugar[:,None]-attachment[None,:],axis=-1)
            with_attachment[c1,2] = np.inf
            exterior = np.linalg.norm(np.vstack((attachment,sugar))[:,None]-local[None,:],axis=-1).min()
            minimum = min(float(exterior),float(with_attachment.min()),
                          float(np.linalg.norm(sugar[:,None]-self_atoms[None,:],axis=-1).min()))
            own = np.linalg.norm(attachment[:,None]-self_atoms[None,:4],axis=-1)
            own[0,1] = np.inf  # CG–CB–CA is an internal bond angle.
            minimum = min(minimum,float(own.min()))
            if minimum >= SCREEN:
                return attachment, sugar, {"chi1_delta_deg":d1,"chi2_delta_deg":d2,"ND2_C1_twist_deg":twist,
                                         "minimum_external_nonlinked_A":minimum,
                                         "minimum_sugar_to_rest_of_structure_A":float(np.linalg.norm(sugar[:,None]-local[None,:],axis=-1).min()),
                                         "ND2_C1_A":float(np.linalg.norm(sugar[c1]-attachment[2]))}
    raise ValueError("no Asn89 placement passed the inter-residue contact screen")


def atom_line(row, serial, chain, number, point):
    return (f"HETATM{serial:5d} "+row[12:20]+f" {chain}{number:4d}    "
            + "".join(f"{v:8.3f}" for v in point) + "  1.00  0.00          "+row[76:78])


def build(construct, *, protein_bytes=None):
    pdb = (PANEL/f"{construct}.pdb").read_bytes() if protein_bytes is None else protein_bytes
    rows = pdb.decode("ascii").splitlines()
    protein = residues(pdb.decode("ascii"))
    native, labels, lines, coords, internal_bonds = template()
    coords, internal = settle_tips(labels, coords)
    # Screen against the metal alternatives as well as all protein chains and earlier glycans.
    from build_site_coordinates import deposited_sites
    context = [xyz(s) for metals,water in deposited_sites().values() for s in [*metals.values(),*water]]
    serial = max(int(r[6:11]) for r in rows if r.startswith("ATOM  "))
    glycans, links, connections, report = [], [], {}, {}
    for chain, gly_chain in zip("ABCD","EFGH"):
        rr = protein[chain][89]
        nearby = [xyz(r) for r in rows if r.startswith("ATOM  ") and (r[21],int(r[22:26])) != (chain,89)]
        side, sugar, report[chain] = place_site(rr,labels,coords,native,np.array(nearby+context))
        context.extend(sugar)
        for name, point in zip(("CG","OD1","ND2"),side):
            old = rr[name]
            if np.linalg.norm(point-xyz(old)) > 1.e-6:
                new = old[:30]+''.join(f"{v:8.3f}" for v in point)+"  1.00  0.00"+old[66:]
                rows[rows.index(old)] = new
        records = {(0,a):r for a,r in rr.items()}
        for name, point in zip(("CG","OD1","ND2"),side):
            old = rr[name]
            records[0,name] = old[:30]+"".join(f"{v:8.3f}" for v in point)+old[54:]
        for (number,atom),row,point in zip(labels,lines,sugar):
            serial += 1
            written = atom_line(row, serial, gly_chain, number, point)
            glycans.append(written)
            records[number,atom] = written
        for n,a,m,b in [*LINKS,*[(i,a,i,b) for i,a,b in internal_bonds]]:
            left = int(records[n,a][6:11])
            right = int(records[m,b][6:11])
            connections.setdefault(left,[]).append(right)
            connections.setdefault(right,[]).append(left)
        for n,a,m,b in LINKS:
            left,right = records[n,a], records[m,b]
            length = np.linalg.norm(xyz(left)-xyz(right))
            links.append("LINK        "+left[12:27]+"               "+right[12:27]+f"  {1555:>6}{1555:>7}{length:6.2f}")
    output = [r for r in rows if r != "END"]
    first = next(j for j,r in enumerate(output) if r.startswith("ATOM  "))
    output[first:first] = ["REMARK 950 ASN89 GLYCAN COORDINATE SENSITIVITY. CHAINS E-H LINK TO A-D.",*links]
    output.extend(glycans)
    for atom,neighbors in sorted(connections.items()):
        output.append(f"CONECT{atom:5d}"+"".join(f"{b:5d}" for b in sorted(neighbors)))
    output.extend(["END",""])
    return "\n".join(output), {"source_sha256":sha(pdb),"chains":report,"template":internal,
                              "glycan_heavy_atoms_per_site":len(labels),"interresidue_LINK_records":len(links)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("construct", choices=ROLES)
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    pdb, report = build(args.construct)
    print(json.dumps(report, indent=2) if args.report else pdb, end="\n" if args.report else "")
