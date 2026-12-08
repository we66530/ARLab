"""Reviewed staged equilibration and immutable trajectory concatenation."""
from pathlib import Path
import uuid, shutil, json
import numpy as np
from base_md import sha,save,validate
from workflow import read_run

def protocol(c):
    if not c.get('production_protocol'): return None
    # 100 ps restrained NVT; four NPT stages of 100 ps each at 5, 1, .2, 0 kcal/mol/A^2.
    if c['timestep']!=2: raise ValueError('Production protocol requires 2 fs timestep')
    return {'nvt_steps':50000,'npt_steps_each':50000,'restraints_kcal_mol_A2':[5.,1.,.2,0.],'selection':'protein and ligand heavy atoms','scope':'staged initial protocol; convergence not guaranteed'}

def production(parent,root,steps,interval,seed,reviewed):
    if reviewed is not True: raise ValueError('Scientific review required')
    from rdkit import Chem
    from complex_md import run
    parent=Path(parent); m=read_run(parent)
    c=dict(m['config'],production_protocol=True,steps=int(steps),interval=int(interval),seed=int(seed),nvt=50000,npt=200000,reviewed=True,parameterize_only=False); validate(c); protocol(c)
    mol=Chem.SDMolSupplier(str(parent/'source_ligand.sdf'),removeHs=False)[0]
    if mol is None: raise ValueError('Invalid ligand')
    return run(parent/'source.pdb',mol,root,c,{'production_protocol_from':str(parent.resolve()),'parent_manifest_sha256':sha(parent/'manifest.json')})

def lineage(tip):
    tip=Path(tip).resolve(); paths=[]; ms=[]; seen=set(); root=tip.parent
    while True:
        if tip in seen or tip.parent!=root or len(paths)>=100: raise ValueError('Invalid continuation lineage')
        seen.add(tip); m=read_run(tip); paths.append(tip); ms.append(m)
        if not m.get('parent_run'): break
        parent=Path(m['parent_run']).resolve()
        if parent.parent!=root or sha(parent/'manifest.json')!=m.get('parent_manifest_sha256'): raise ValueError('Parent hash mismatch')
        tip=parent
    paths.reverse(); ms.reverse(); end=0; base=ms[0]
    for m in ms:
        c=m['config']; start=m.get('start_step',0)
        if start!=end or m.get('end_step',start+c['steps'])!=start+c['steps']: raise ValueError('Trajectory step discontinuity')
        if any(c.get(k)!=base['config'].get(k) for k in ('timestep','interval','seed','platform')) or any(m['outputs'][k]!=base['outputs'][k] for k in ('topology.pdb','system.xml','integrator.xml','prepared_ligand.sdf')): raise ValueError('Incompatible trajectory lineage')
        end=start+c['steps']
    return paths,ms,end

def concatenate(tip,root):
    import mdtraj as md
    paths,ms,end=lineage(tip); root=Path(root); root.mkdir(parents=True,exist_ok=True); base=ms[0]; interval=base['config']['interval']; N=base['total_atoms']; estimate=12*N*(end//interval)
    if estimate>shutil.disk_usage(root).free*.8: raise ValueError('Insufficient disk space')
    hashes=[sha(p/'manifest.json') for p in paths]; out=root/uuid.uuid4().hex[:16]; out.mkdir(); mp=out/'manifest.json'
    m=dict(base,status='RUNNING',stage='concatenation',config=dict(base['config'],steps=end),start_step=0,end_step=end,production_ps=end*base['config']['timestep']/1000,scope='derived analysis-only concatenated trajectory; not an independent replicate or restart source',segments=[{'path':str(p),'manifest_sha256':h} for p,h in zip(paths,hashes)])
    m.pop('outputs',None); save(mp,m)
    try:
        for k in ('topology.pdb','prepared_ligand.sdf','source.pdb','source_ligand.sdf','system.xml'): shutil.copyfile(paths[0]/k,out/k)
        top=md.load_topology(str(out/'topology.pdb'))
        with md.formats.DCDTrajectoryFile(str(out/'trajectory.dcd'),'w') as writer:
            for p,meta in zip(paths,ms):
                seen=0
                for q in md.iterload(str(p/'trajectory.dcd'),top=top,chunk=50):
                    if q.n_atoms!=N or q.unitcell_vectors is None or not np.isfinite(q.xyz).all() or not np.isfinite(q.unitcell_vectors).all() or np.any(np.linalg.det(q.unitcell_vectors)<=0): raise ValueError('Invalid trajectory frame')
                    writer.write(q.xyz*10,q.unitcell_lengths*10,q.unitcell_angles); seen+=q.n_frames
                if seen!=meta['config']['steps']//interval: raise ValueError('Segment frame count mismatch')
        if any(sha(p/'manifest.json')!=h or sha(p/'trajectory.dcd')!=meta['outputs']['trajectory.dcd'] for p,h,meta in zip(paths,hashes,ms)): raise ValueError('Source changed')
        # DCD writer does not preserve physical time header; write explicit frame timeline.
        import pandas as pd
        pd.DataFrame({'frame':np.arange(end//interval),'production_step':np.arange(interval,end+1,interval),'time_ps':np.arange(interval,end+1,interval)*base['config']['timestep']/1000}).to_csv(out/'timeline.csv',index=False)
        m.update(status='COMPLETE',stage='done',outputs={p.name:sha(p) for p in out.iterdir() if p!=mp})
    except Exception as e: m.update(status='FAILED',error=str(e)); raise
    finally: save(mp,m)
    return out
