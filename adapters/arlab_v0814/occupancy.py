import csv, hashlib, json, uuid
from pathlib import Path
import numpy as np
import mdtraj as md
from rdkit import Chem, RDConfig
from rdkit.Chem import ChemicalFeatures

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()

def ligand_roles(m):
    factory=ChemicalFeatures.BuildFeatureFactory(str(Path(RDConfig.RDDataDir)/'BaseFeatures.fdef'))
    accept=set(); donors=set()
    for f in factory.GetFeaturesForMol(m):
        if f.GetFamily()=='Acceptor': accept.update(f.GetAtomIds())
        if f.GetFamily()=='Donor': donors.update(f.GetAtomIds())
    # RDKit feature definitions can omit anionic oxygen; include it explicitly.
    accept.update(a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()==8 and a.GetFormalCharge()==-1)
    return donors,accept

def candidates(top,n,m):
    atoms=list(top.atoms); l=len(m.GetAtoms()); adj=[set() for _ in atoms]
    for a,b in top.bonds:
        adj[a.index].add(b.index); adj[b.index].add(a.index)
    for i,a in enumerate(m.GetAtoms()):
        t=atoms[n+i]
        if t.name!=f'{a.GetSymbol()}{i+1}' or t.element.atomic_number!=a.GetAtomicNum(): raise ValueError('Ligand atom order mismatch')
        for b in a.GetNeighbors(): adj[n+i].add(n+b.GetIdx())
    ld,la=ligand_roles(m); pd=[]; pa=[]; ld_pairs=[]
    for a in atoms[:n]:
        i=a.index; el=a.element.symbol; name=a.name; res=a.residue.name
        hs=[j for j in adj[i] if atoms[j].element.symbol=='H']
        if el in ('N','O'): pd.extend((i,j) for j in hs)
        if el=='O' or (el=='N' and res in ('HIS','HID','HIE','HIP') and name in ('ND1','NE2') and not hs and res!='HIP'):
            pa.append(i)
    for i in ld:
        if atoms[n+i].element.symbol in ('N','O'):
            ld_pairs.extend((n+i,j) for j in adj[n+i] if atoms[j].element.symbol=='H')
    la=[n+i for i in la if atoms[n+i].element.symbol in ('N','O')]
    return np.asarray([(d,h,a) for d,h in pd for a in la]+[(d,h,a) for d,h in ld_pairs for a in pa],dtype=int).reshape(-1,3)

def mask(traj,triples,distance=2.5,angle=120):
    if not len(triples): return np.zeros((traj.n_frames,0),bool)
    d=md.compute_distances(traj,triples[:,[1,2]],periodic=True)*10
    a=np.degrees(md.compute_angles(traj,triples,periodic=True))
    return (d<distance)&(a>angle)

def label(a):
    r=a.residue; return f'{getattr(r.chain,"chain_id",None) or r.chain.index}:{r.name}{r.resSeq}[{r.index}]:{a.name}'

def write_csv(path,fields,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

def analyze(run,root,stride=1,discard=0,distance=2.5,angle=120):
    if not (1<=stride<=1000 and discard>=0 and 1.5<=distance<=3.5 and 90<=angle<180): raise ValueError('Invalid analysis settings')
    run=Path(run); root=Path(root); m=json.loads((run/'manifest.json').read_text())
    if m['status']!='COMPLETE': raise ValueError('Completed complex MD required')
    names=['topology.pdb','trajectory.dcd','prepared_ligand.sdf']; hashes={x:sha(run/x) for x in names}
    if any(m['outputs'].get(x)!=h for x,h in hashes.items()): raise ValueError('Source hash mismatch')
    n=int(m['protein_atoms']); ids=m['ligand_indices']; mol=Chem.SDMolSupplier(str(run/names[2]),removeHs=False)[0]
    if mol is None or ids!=list(range(n,n+mol.GetNumAtoms())): raise ValueError('Ligand index mismatch')
    top=md.load_topology(str(run/names[0])); 
    if top.n_atoms!=m['total_atoms']: raise ValueError('Topology atom count mismatch')
    if any(not a.residue.is_protein for a in list(top.atoms)[:n]): raise ValueError('Unexpected nonprotein residue in protein selection')
    triples=candidates(top,n,mol); atoms=list(top.atoms); groups={}; pairs={}
    for k,(d,h,a) in enumerate(triples):
        p=atoms[d if d<n else a]; groups.setdefault(label(p).rsplit(':',1)[0],[]).append(k); pairs.setdefault((int(d),int(a)),[]).append(k)
    counts=np.zeros(len(triples),np.int64); gc={k:0 for k in groups}; pc={k:0 for k in pairs}; frames=[]; events=[]; seen=0; sampled=0; any_count=0
    dt=m['config']['timestep']*m['config']['interval']/1000
    for q in md.iterload(str(run/names[1]),top=top,chunk=100,atom_indices=np.arange(n+len(ids))):
        idx=np.arange(seen,seen+q.n_frames); seen+=q.n_frames; keep=(idx>=discard)&((idx-discard)%stride==0); idx=idx[keep]; q=q[keep]
        if not len(idx): continue
        if q.unitcell_vectors is None or not np.isfinite(q.unitcell_vectors).all() or np.any(np.linalg.det(q.unitcell_vectors)<=0) or not np.isfinite(q.xyz).all(): raise ValueError('Invalid periodic box or coordinates')
        b=mask(q,triples,distance,angle); counts+=b.sum(0); sampled+=len(idx); any_count+=int(b.any(1).sum())
        for k,v in groups.items(): gc[k]+=int(b[:,v].any(1).sum())
        for k,v in pairs.items(): pc[k]+=int(b[:,v].any(1).sum())
        for j,i in enumerate(idx):
            frames.append({'frame':int(i),'time_ps':float((i+1)*dt),'triplet_count':int(b[j].sum()),'residue_count':sum(bool(b[j,v].any()) for v in groups.values())})
            for k in np.flatnonzero(b[j]): events.append({'frame':int(i),'bond_id':int(k)})
    if not sampled: raise ValueError('No sampled frames')
    if seen!=m['config']['steps']//m['config']['interval']: raise ValueError('Unexpected trajectory frame count')
    if any(sha(run/x)!=h for x,h in hashes.items()): raise ValueError('Input changed during analysis')
    folder=root/uuid.uuid4().hex[:16]; folder.mkdir(parents=True)
    rows=[{'bond_id':k,'donor':label(atoms[d]),'hydrogen':label(atoms[h]),'acceptor':label(atoms[a]),'direction':'protein_donor' if d<n else 'ligand_donor','frames_present':int(counts[k]),'occupancy_pct':100*counts[k]/sampled} for k,(d,h,a) in enumerate(triples)]
    write_csv(folder/'bonds.csv',['bond_id','donor','hydrogen','acceptor','direction','frames_present','occupancy_pct'],rows)
    write_csv(folder/'residues.csv',['residue','frames_present','occupancy_pct'],[{'residue':k,'frames_present':v,'occupancy_pct':100*v/sampled} for k,v in gc.items()])
    write_csv(folder/'atom_pairs.csv',['donor','acceptor','frames_present','occupancy_pct'],[{'donor':label(atoms[d]),'acceptor':label(atoms[a]),'frames_present':v,'occupancy_pct':100*v/sampled} for (d,a),v in pc.items()])
    write_csv(folder/'frames.csv',['frame','time_ps','triplet_count','residue_count'],frames); write_csv(folder/'events.csv',['frame','bond_id'],events)
    report={'status':'COMPLETE','source':str(run),'source_hashes':hashes,'source_manifest_sha256':sha(run/'manifest.json'),'ligand_identity':m.get('ligand_identity'),'frames_total':seen,'frames_analyzed':sampled,'stride':stride,'discard_frames':discard,'distance_HA_A':distance,'angle_DHA_deg':angle,'any_hbond_pct':100*any_count/sampled,'candidate_triplets':len(triples),'method':'direct N/O hydrogen bonds; RDKit ligand features; protein O and unprotonated histidine N acceptors; periodic geometry; residue union occupancy','mdtraj_version':md.__version__,'outputs':{p.name:sha(p) for p in folder.glob('*.csv')}}
    (folder/'report.json').write_text(json.dumps(report,indent=2)); return folder
