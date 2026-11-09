"""Geometry and constrained-gradient checks shared by membrane preparations."""
import itertools
import numpy as np


def constraint_arrays(system):
    from openmm import unit
    pairs, targets = [], []
    for i in range(system.getNumConstraints()):
        a,b,d=system.getConstraintParameters(i)
        pairs.append((int(a),int(b))); targets.append(d.value_in_unit(unit.nanometer))
    pairs=np.asarray(pairs,dtype=int).reshape(-1,2); targets=np.asarray(targets,dtype=float)
    if not np.isfinite(targets).all() or np.any(targets<=0) or len({tuple(sorted(p)) for p in pairs})!=len(pairs):
        raise ValueError('invalid or duplicate constraint targets')
    return pairs,targets


def constraint_error(q,box,pairs,targets):
    q=np.asarray(q,dtype=float);box=np.asarray(box,dtype=float)
    if not np.isfinite(q).all() or not np.isfinite(box).all() or np.any(box<=0):raise ValueError('invalid geometry')
    delta=q[pairs[:,0]]-q[pairs[:,1]];delta-=box*np.rint(delta/box)
    errors=np.abs(np.linalg.norm(delta,axis=1)/targets-1)
    return float(np.max(errors,initial=0.))


def tangent_forces(q,forces,box,pairs):
    """Orthogonal Cartesian projection F-J.T solve(J J.T,J F).

    Connected hydrogen-bond/water constraint components are solved separately;
    rank-deficient components fail rather than using a hidden pseudoinverse.
    This is a minimizer residual, not the constrained equations of motion.
    """
    q=np.asarray(q,dtype=float);forces=np.asarray(forces,dtype=float);box=np.asarray(box,dtype=float)
    if q.shape!=forces.shape or q.ndim!=2 or q.shape[1]!=3 or not np.isfinite(q).all() or not np.isfinite(forces).all():raise ValueError('invalid force data')
    if box.shape!=(3,) or np.any(box<=0) or not np.isfinite(box).all():raise ValueError('invalid cell')
    adjacency={}
    for i,(a,b) in enumerate(pairs):
        adjacency.setdefault(int(a),[]).append(i); adjacency.setdefault(int(b),[]).append(i)
    result=forces.copy();seen=set()
    for start in adjacency:
        if start in seen:continue
        stack=[start];atoms=set();edges=set()
        while stack:
            atom=stack.pop()
            if atom in atoms:continue
            atoms.add(atom);seen.add(atom)
            for edge in adjacency[atom]:
                edges.add(edge);stack.extend(int(i) for i in pairs[edge] if i not in atoms)
        indexes=sorted(atoms);lookup={a:i for i,a in enumerate(indexes)}
        if len(indexes)>32:raise ValueError('constraint component exceeds the declared hydrogen-bond projection domain')
        jacobian=np.zeros((len(edges),3*len(indexes)))
        for row,edge in enumerate(sorted(edges)):
            a,b=pairs[edge];delta=q[a]-q[b];delta-=box*np.rint(delta/box)
            length=np.linalg.norm(delta)
            if not np.isfinite(length) or length<=1e-12:raise ValueError('degenerate constraint')
            delta/=length
            jacobian[row,3*lookup[a]:3*lookup[a]+3]=delta
            jacobian[row,3*lookup[b]:3*lookup[b]+3]=-delta
        gram=jacobian@jacobian.T
        if np.linalg.cond(gram)>1e10:raise ValueError('rank-deficient constraint network')
        force=forces[indexes].reshape(-1)
        result[indexes]=(force-jacobian.T@np.linalg.solve(gram,jacobian@force)).reshape(-1,3)
    return result


def whole_molecules(q,box,bonds):
    q=np.asarray(q,dtype=float);box=np.asarray(box,dtype=float)
    if not np.isfinite(q).all() or not np.isfinite(box).all() or np.any(box<=0):raise ValueError('invalid molecule geometry')
    adjacency=[[] for _ in q]
    for a,b in bonds:adjacency[a].append(b);adjacency[b].append(a)
    result=q.copy();owners=np.full(len(q),-1,dtype=int);group=0
    for start in range(len(q)):
        if owners[start]>=0:continue
        owners[start]=group;stack=[start]
        while stack:
            a=stack.pop()
            for b in adjacency[a]:
                delta=q[b]-q[a];delta-=box*np.rint(delta/box)
                if np.any(abs(abs(delta)-box/2)<1e-8):raise ValueError('ambiguous periodic bond image')
                candidate=result[a]+delta
                if owners[b]<0:result[b]=candidate;owners[b]=group;stack.append(b)
                elif owners[b]!=group or np.linalg.norm(result[b]-candidate)>1e-7:raise ValueError('inconsistent periodic bond cycle')
        group+=1
    return result,owners


def heavy_contact_lower_bound(q,box,owners,masses,search_nm=.4):
    """Minimum intermolecular heavy distance inside search, else a lower bound."""
    counts=np.maximum(np.floor(box/search_nm).astype(int),1)
    bins={}; best=search_nm; pair=None
    for atom in np.flatnonzero(np.asarray(masses)>2.1):
        key=tuple((np.floor(np.mod(q[atom],box)/box*counts).astype(int)%counts).tolist())
        neighbors={tuple(((np.array(key)+offset)%counts).tolist()) for offset in itertools.product((-1,0,1),repeat=3)}
        for neighbor in neighbors:
            for other in bins.get(neighbor,[]):
                if owners[atom]==owners[other]:continue
                delta=q[atom]-q[other];delta-=box*np.rint(delta/box)
                distance=float(np.linalg.norm(delta))
                if distance<best:best=distance;pair=[int(atom),int(other)]
        bins.setdefault(key,[]).append(atom)
    return {'distance_nm':best,'pair':pair,'is_lower_bound':pair is None,'search_nm':search_nm}
