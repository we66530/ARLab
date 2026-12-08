from pathlib import Path
import numpy as np

def metrics(xyz,ca,lig,protein_heavy):
    from scipy.spatial.distance import cdist
    return (np.sqrt(np.mean(np.sum((xyz[:,ca]-xyz[0,ca])**2,axis=2),axis=1))*10,
            np.sqrt(np.mean(np.sum((xyz[:,lig]-xyz[0,lig])**2,axis=2),axis=1))*10,
            np.array([cdist(x[lig],x[protein_heavy]).min()*10 for x in xyz]),
            np.sqrt(np.mean(np.sum((xyz[:,ca]-xyz[:,ca].mean(axis=0))**2,axis=2),axis=0))*10)

def analyze(folder,m):
    import mdtraj as md
    folder=Path(folder); top=md.load_topology(str(folder/'topology.pdb'))
    n=m['protein_atoms']; ids=np.arange(n+len(m['ligand_indices'])); lig=np.array(m['ligand_heavy_indices'])
    q=md.load_dcd(str(folder/'trajectory.dcd'),top=top,atom_indices=ids)
    ca=np.array([a.index for a in q.top.atoms if a.index<n and a.name=='CA']); ph=np.array([a.index for a in q.top.atoms if a.index<n and a.element.symbol!='H'])
    if len(ca)<3 or len(lig)<1: raise ValueError('Invalid analysis selection')
    # DCD was written unwrapped; move ligand as a whole to the nearest image of its initial relative position.
    # This is a bound-pose diagnostic, not an unbinding diffusion analysis.
    rel=q.xyz[:,lig].mean(1)-q.xyz[:,ca].mean(1); ref=rel[0].copy()
    if q.unitcell_vectors is not None:
        for i,box in enumerate(q.unitcell_vectors):
            shift=np.round((rel[i]-ref)@np.linalg.inv(box))@box
            q.xyz[i,n:]-=shift
    q.superpose(q,0,atom_indices=ca)
    return q,metrics(q.xyz,ca,lig,ph)
