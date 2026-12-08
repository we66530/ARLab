"""Exploratory geometry fingerprints: contact/H bonds plus ionic, nonpolar and aromatic contacts."""
from pathlib import Path
import json, itertools
import numpy as np
import pandas as pd
import mdtraj as md
from rdkit import Chem
from dynamic import inspect, analyze, read_result, residue_label
from base_md import sha, save

TYPES=('salt_bridge','nonpolar_contact','pi_parallel','pi_tshape','cation_pi')

def image(v,box):
    # Reduced triclinic cell: check neighbors of rounded fractional vector.
    f=v@np.linalg.inv(box); f-=np.round(f)
    candidates=(f[...,None,:]+np.array(list(itertools.product((-1,0,1),repeat=3))))@box
    return np.take_along_axis(candidates,np.argmin(np.sum(candidates*candidates,axis=-1),axis=-1)[...,None,None],axis=-2)[...,0,:]

def ring_geometry(x,ids,box):
    a=x[ids]; a=a[0]+image(a-a[0],box); c=a.mean(0)
    _,s,v=np.linalg.svd(a-c,full_matrices=False)
    if len(s)<3 or s[1]<1e-6: raise ValueError('Degenerate aromatic ring')
    return c,v[-1]

def ring_kind(a,b,box):
    ca,na=a; cb,nb=b; v=image(cb-ca,box); d=np.linalg.norm(v)
    if d>0.55 or d<1e-8: return None
    angle=np.degrees(np.arccos(np.clip(abs(na@nb),0,1)))
    # centroid separation and approximate lateral offset for face-to-face geometry
    offset=np.linalg.norm(v-(v@na)*na)
    if angle<=30 and offset<=0.25: return 'pi_parallel'
    if angle>=60 and min(np.linalg.norm(v-(v@na)*na),np.linalg.norm(v-(v@nb)*nb))<=0.30: return 'pi_tshape'
    return None

def cation_pi(point,ring,box):
    c,n=ring; v=image(point-c,box); d=np.linalg.norm(v)
    return d<=0.60 and abs(v@n)>=0.20 and np.linalg.norm(v-(v@n)*n)<=0.25

def groups(top,n,mol):
    atoms=list(top.atoms); residues=list(dict.fromkeys(a.residue for a in atoms[:n])); adj={a.index:[] for a in atoms[:n]}
    for a,b in top.bonds:
        if a.index<n and b.index<n: adj[a.index].append(b); adj[b.index].append(a)
    # Formal ionic groups, not individual force-field partial charges.
    pos=set(); neg=set(); nonpolar=set(); lr=[]
    for a in mol.GetAtoms():
        i=n+a.GetIdx(); q=a.GetFormalCharge()
        if q>0: pos.add(i)
        if q<0: neg.add(i)
        if a.GetAtomicNum()==6 and all(b.GetAtomicNum() in (1,6) for b in a.GetNeighbors()): nonpolar.add(i)
    for match in mol.GetSubstructMatches(Chem.MolFromSmarts('[CX3](=[OX1])[O-]')): neg.update(n+i for i in match[1:])
    for r in mol.GetRingInfo().AtomRings():
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r): lr.append([n+i for i in r])
    result=[]
    for r in residues:
        names={a.name:a.index for a in r.atoms}; pp=set(); pn=set(); pr=[]
        if r.name=='ARG': pp.update(names[k] for k in ('NH1','NH2','NE') if k in names)
        if r.name=='LYS' and 'NZ' in names and sum(b.element.symbol=='H' for b in adj[names['NZ']])==3: pp.add(names['NZ'])
        if r.name in ('HIS','HIP') and all(k in names and any(b.element.symbol=='H' for b in adj[names[k]]) for k in ('ND1','NE2')): pp.update(names[k] for k in ('ND1','NE2'))
        for keys in [('OD1','OD2')] if r.name=='ASP' else [('OE1','OE2')] if r.name=='GLU' else []:
            if all(k in names for k in keys) and not any(b.element.symbol=='H' for k in keys for b in adj[names[k]]): pn.update(names[k] for k in keys)
        if 'OXT' in names and 'O' in names and not any(b.element.symbol=='H' for k in ('O','OXT') for b in adj[names[k]]): pn.update(names[k] for k in ('O','OXT'))
        if 'N' in names and sum(b.element.symbol=='H' for b in adj[names['N']])>= (2 if r.name=='PRO' else 3): pp.add(names['N'])
        rings={'PHE':[('CG','CD1','CE1','CZ','CE2','CD2')],'TYR':[('CG','CD1','CE1','CZ','CE2','CD2')],'HIS':[('CG','ND1','CE1','NE2','CD2')],'TRP':[('CG','CD1','NE1','CE2','CD2'),('CD2','CE2','CZ2','CH2','CZ3','CE3')]}
        for keys in rings.get(r.name,[]):
            if all(k in names for k in keys): pr.append([names[k] for k in keys])
        pc={a.index for a in r.atoms if a.element.symbol=='C' and adj[a.index] and all(b.element.symbol in ('C','H') for b in adj[a.index])}
        result.append((sorted(pp),sorted(pn),sorted(pc),pr))
    return residues,result,sorted(pos),sorted(neg),sorted(nonpolar),lr

def extended(run,root,discard=0,stride=1):
    run=Path(run); m,hashes,top,n,ids,_=inspect(run); mol=Chem.SDMolSupplier(str(run/'prepared_ligand.sdf'),removeHs=False)[0]
    out=analyze(run,root,discard=discard,stride=stride); report,res,frames,bits=read_result(out)
    rr,pg,lp,ln,lc,lr=groups(top,n,mol); expected=frames.frame.to_numpy(); extra=[]; seen=0
    pairsets=[]; slices=[]
    for pp,pn,pc,pr in pg:
        for a,b in [(list(itertools.product(pp,ln))+list(itertools.product(pn,lp)),4.0),(list(itertools.product(pc,lc)),4.5)]:
            start=len(pairsets); pairsets.extend(a); slices.append((start,len(pairsets),b))
    pairsets=np.asarray(pairsets,dtype=int).reshape(-1,2)
    if len(expected)*len(rr)*8>50_000_000: raise ValueError('Extended fingerprint size limit; increase stride')
    for q in md.iterload(str(run/'trajectory.dcd'),top=top,chunk=max(1,min(50,1000000//max(1,len(pairsets)))),atom_indices=np.arange(n+len(ids))):
        ix=np.arange(seen,seen+q.n_frames); seen+=q.n_frames; q=q[np.isin(ix,expected)]
        if not q.n_frames: continue
        f=np.zeros((q.n_frames,len(rr),len(TYPES)),bool)
        if len(pairsets):
            d=md.compute_distances(q,pairsets,periodic=True)*10
            for k,(a,b,c) in enumerate(slices):
                if b>a: f[:,k//2,k%2]=(d[:,a:b]<c).any(1)
        for t,(x,box) in enumerate(zip(q.xyz,q.unitcell_vectors)):
            lrg=[ring_geometry(x,r,box) for r in lr]
            for j,(pp,pn,pc,pr) in enumerate(pg):
                prg=[ring_geometry(x,r,box) for r in pr]
                for a,b in itertools.product(prg,lrg):
                    kind=ring_kind(a,b,box)
                    if kind: f[t,j,TYPES.index(kind)]=True
                f[t,j,4]=any(cation_pi(x[i],r,box) for i,r in itertools.chain(itertools.product(pp,lrg),itertools.product(lp,prg)))
        extra.append(f)
    e=np.concatenate(extra)
    if len(e)!=len(bits) or seen!=report['frames_total'] or any(sha(run/k)!=v for k,v in hashes.items()) or sha(run/'manifest.json')!=report['manifest_sha256']: raise ValueError('Source or frame mismatch')
    # Preserve original report and outputs; new child report has its own checksums.
    dest=out/'chemical'; dest.mkdir(); features=pd.read_csv(out/'features.csv'); rows=[]
    for j,r in enumerate(rr):
        for k,t in enumerate(TYPES): rows.append({'feature_index':len(features)+j*len(TYPES)+k,'residue_index':r.index,'residue':residue_label(r),'type':t})
    pd.concat([features,pd.DataFrame(rows)],ignore_index=True).to_csv(dest/'features.csv',index=False)
    for k,t in enumerate(TYPES): res[t+'_pct']=e[:,:,k].mean(0)*100
    res.to_csv(dest/'residues.csv',index=False); np.savez_compressed(dest/'fingerprint.npz',bits=np.concatenate([bits,e.reshape(len(e),-1)],axis=1),frames=expected)
    save(dest/'report.json',{'status':'COMPLETE','source_manifest_sha256':report['manifest_sha256'],'base_report_sha256':sha(out/'report.json'),'frames':len(e),'scope':'heuristic direct contacts; ionic atom distance <4 A, nonpolar carbon <4.5 A, aromatic geometry; no water bridges or metal coordination; not PLIP equivalence','outputs':{p.name:sha(p) for p in dest.iterdir()}})
    return out
