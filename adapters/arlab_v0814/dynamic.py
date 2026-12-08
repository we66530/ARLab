"""Read-only analysis of completed ARLab v083 complex trajectories."""
import json, uuid
from pathlib import Path
import numpy as np
import pandas as pd
import mdtraj as md
from rdkit import Chem
from occupancy import sha, candidates, mask, label

FILES=['topology.pdb','trajectory.dcd','prepared_ligand.sdf']

def inspect(run):
    run=Path(run); m=json.loads((run/'manifest.json').read_text())
    if m.get('status')!='COMPLETE': raise ValueError('Completed complex MD required')
    hashes={k:sha(run/k) for k in FILES}
    if any(m['outputs'].get(k)!=v for k,v in hashes.items()): raise ValueError('Source hash mismatch')
    top=md.load_topology(str(run/FILES[0])); n=int(m['protein_atoms']); ids=m['ligand_indices']
    mol=Chem.SDMolSupplier(str(run/FILES[2]),removeHs=False)[0]
    if mol is None or ids!=list(range(n,n+mol.GetNumAtoms())) or top.n_atoms!=m['total_atoms']: raise ValueError('Atom mapping mismatch')
    atoms=list(top.atoms)
    if not n or not ids or any(not a.residue.is_protein for a in atoms[:n]): raise ValueError('Invalid protein selection')
    triples=candidates(top,n,mol) # verifies ligand atom names and elements
    return m,hashes,top,n,ids,triples

def residue_label(r):
    return label(next(iter(r.atoms))).rsplit(':',1)[0]

def analyze(run,root,discard=0,stride=1,cutoff=4.5,ha=2.5,angle=120):
    if not (0<=discard and 1<=stride<=1000 and 2<=cutoff<=8 and 1.5<=ha<=3.5 and 90<=angle<180): raise ValueError('Invalid settings')
    run=Path(run); manifest_hash=sha(run/'manifest.json'); m,hashes,top,n,ids,triples=inspect(run)
    atoms=list(top.atoms); residues=list(dict.fromkeys(a.residue for a in atoms[:n])); rmap={r.index:i for i,r in enumerate(residues)}
    lig=[i for i in ids if atoms[i].element.atomic_number>1]
    pairs=[]; slices=[]
    for r in residues:
        start=len(pairs); pairs.extend((a.index,j) for a in r.atoms if a.index<n and a.element.atomic_number>1 for j in lig); slices.append((start,len(pairs)))
    pairs=np.asarray(pairs,int).reshape(-1,2)
    if not len(pairs) or any(a==b for a,b in slices): raise ValueError('No heavy atoms in selection')
    groups={}
    for k,(d,h,a) in enumerate(triples):
        key=(rmap[atoms[d if d<n else a].residue.index], 'protein_donor' if d<n else 'ligand_donor'); groups.setdefault(key,[]).append(k)
    features=[(i,t) for i in range(len(residues)) for t in ('contact','protein_donor','ligand_donor')]
    folder=Path(root)/uuid.uuid4().hex[:16]; folder.mkdir(parents=True)
    report={'status':'RUNNING','source':str(run.resolve())}; rp=folder/'report.json'; rp.write_text(json.dumps(report))
    try:
        frames=[]; blocks=[]; minima=[]; seen=0
        dt=m['config']['timestep']*m['config']['interval']/1000
        # Bound intermediate matrices, including hydrogen bond candidate geometry.
        chunk=max(1,min(100,2_000_000//max(len(pairs),len(triples),1)))
        expected=m['config']['steps']//m['config']['interval']
        if ((max(0,expected-discard)+stride-1)//stride)*len(features)>50_000_000: raise ValueError('Fingerprint size limit; increase stride')
        for q in md.iterload(str(run/FILES[1]),top=top,chunk=chunk,atom_indices=np.arange(n+len(ids))):
            idx=np.arange(seen,seen+q.n_frames); seen+=q.n_frames; keep=(idx>=discard)&((idx-discard)%stride==0); idx=idx[keep]; q=q[keep]
            if not len(idx): continue
            if q.unitcell_vectors is None or not np.isfinite(q.unitcell_vectors).all() or np.any(np.linalg.det(q.unitcell_vectors)<=0) or not np.isfinite(q.xyz).all(): raise ValueError('Invalid periodic coordinates')
            d=md.compute_distances(q,pairs,periodic=True)*10
            b=mask(q,triples,ha,angle); f=np.zeros((len(idx),len(residues),3),bool)
            for j,(a,z) in enumerate(slices): f[:,j,0]=d[:,a:z].min(1)<cutoff
            for (j,direction),ks in groups.items(): f[:,j,1 if direction=='protein_donor' else 2]=b[:,ks].any(1)
            blocks.append(f); frames.extend(idx.tolist()); minima.extend(d.min(1).tolist())
        if seen!=expected or not frames: raise ValueError('Unexpected frame count or empty selection')
        if sha(run/'manifest.json')!=manifest_hash or any(sha(run/k)!=v for k,v in hashes.items()): raise ValueError('Source changed during analysis')
        f=np.concatenate(blocks); freq=f.mean(0)*100; union=f[:,:,1:].any(2).mean(0)*100
        table=pd.DataFrame({'residue_index':[r.index for r in residues],'residue':[residue_label(r) for r in residues],'contact_pct':freq[:,0],'protein_donor_pct':freq[:,1],'ligand_donor_pct':freq[:,2],'any_hbond_pct':union})
        table.to_csv(folder/'residues.csv',index=False)
        pd.DataFrame({'frame':frames,'time_ps':(np.asarray(frames)+1)*dt+m.get('start_step',0)*m['config']['timestep']/1000,'contact_residues':f[:,:,0].sum(1),'hbond_residues':f[:,:,1:].any(2).sum(1),'minimum_distance_A':minima}).to_csv(folder/'frames.csv',index=False)
        np.savez_compressed(folder/'fingerprint.npz',bits=f.reshape(len(frames),-1),frames=frames)
        pd.DataFrame([{'feature_index':k,'residue_index':residues[i].index,'residue':residue_label(residues[i]),'type':t} for k,(i,t) in enumerate(features)]).to_csv(folder/'features.csv',index=False)
        report.update(status='COMPLETE',source_hashes=hashes,manifest_sha256=manifest_hash,ligand_identity=m.get('ligand_identity'),config=m['config'],frames_total=seen,frames_analyzed=len(frames),discard=discard,stride=stride,contact_cutoff_A=cutoff,hbond_HA_A=ha,hbond_angle_deg=angle,any_contact_pct=float(f[:,:,0].any(1).mean()*100),any_hbond_pct=float(f[:,:,1:].any((1,2)).mean()*100),analysis_scope='closest-heavy proximity and direct N/O hydrogen bonds; not salt bridges or full chemical interaction fingerprint',outputs={p.name:sha(p) for p in folder.iterdir() if p!=rp})
    except Exception as e:
        report.update(status='FAILED',error=str(e)); raise
    finally: rp.write_text(json.dumps(report,indent=2))
    return folder

def jaccard(bits):
    a=np.asarray(bits,dtype=np.int64); inter=a@a.T; counts=a.sum(1); union=counts[:,None]+counts[None,:]-inter
    return np.divide(inter,union,out=np.full(inter.shape,np.nan),where=union!=0)

def read_result(folder):
    folder=Path(folder); r=json.loads((folder/'report.json').read_text())
    if r['status']!='COMPLETE' or any(sha(folder/k)!=v for k,v in r['outputs'].items()): raise ValueError('Invalid analysis report or output hash')
    return r,pd.read_csv(folder/'residues.csv'),pd.read_csv(folder/'frames.csv'),np.load(folder/'fingerprint.npz',allow_pickle=False)['bits']
