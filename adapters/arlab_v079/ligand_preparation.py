from pathlib import Path
import hashlib, json, io, shutil, subprocess, uuid
from datetime import datetime, timezone
from importlib.metadata import version
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

def sha(data): return hashlib.sha256(data).hexdigest()
def identity(m): return Chem.MolToInchiKey(Chem.RemoveHs(m))
def read_source(path):
    path=Path(path); data=path.read_bytes()
    mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(data),removeHs=False))
    if len(mols)!=1 or mols[0] is None: raise ValueError('Expected one valid molecule')
    m=mols[0]
    if len(Chem.GetMolFrags(m))!=1: raise ValueError('Multiple fragments: manual chemical-state review required')
    if not identity(m): raise ValueError('Missing InChIKey')
    meta=None
    if path.name.endswith(('_2d.sdf','_3d.sdf')):
        kind=path.stem.rsplit('_',1)[1]
        meta=json.loads((path.parent/f'{kind}_manifest.json').read_text())
        if sha(data)!=meta['sha256'] or identity(m)!=meta['properties']['InChIKey']: raise ValueError('D09 provenance mismatch')
    return m,data,meta

def conformer(m,mode,n=8,seed=42):
    m=Chem.AddHs(Chem.Mol(m),addCoords=True)
    if mode=='preserve':
        if m.GetNumConformers()!=1 or not m.GetConformer().Is3D(): raise ValueError('Existing 3D coordinates required')
        return m,[]
    if mode!='generate' or not 1<=n<=32: raise ValueError('Invalid conformer settings')
    m.RemoveAllConformers(); p=AllChem.ETKDGv3(); p.randomSeed=seed; p.numThreads=1
    ids=list(AllChem.EmbedMultipleConfs(m,numConfs=n,params=p))
    if not ids: raise ValueError('Embedding failed')
    if not AllChem.MMFFHasAllMoleculeParams(m): raise ValueError('MMFF parameters unavailable; manual review required')
    results=AllChem.MMFFOptimizeMoleculeConfs(m,numThreads=1,maxIters=500)
    rows=[{'id':int(i),'status':int(s),'energy':float(e)} for i,(s,e) in zip(ids,results)]
    valid=[r for r in rows if r['status']==0 and np.isfinite(r['energy'])]
    if not valid: raise ValueError('No converged MMFF conformer')
    best=min(valid,key=lambda r:r['energy']); c=Chem.Conformer(m.GetConformer(best['id'])); m.RemoveAllConformers(); m.AddConformer(c,assignId=True)
    return m,rows

def prepare(path,root,mode,n=8,seed=42,approved=False):
    if not approved: raise ValueError('Human review required')
    root=Path(root); run=root/uuid.uuid4().hex; run.mkdir(parents=True)
    report={'status':'FAILED','source':str(path),'mode':mode,'seed':seed,'requested_conformers':n,'utc':datetime.now(timezone.utc).isoformat()}
    try:
        m,data,meta=read_source(path); (run/'source.sdf').write_bytes(data)
        report.update(source_sha256=sha(data),source_manifest=meta,inchikey=identity(m),formal_charge=Chem.GetFormalCharge(m),smiles=Chem.MolToSmiles(Chem.RemoveHs(m)),rdkit=version('rdkit'))
        out,energies=conformer(m,mode,n,seed)
        if identity(out)!=identity(m) or Chem.GetFormalCharge(out)!=Chem.GetFormalCharge(m): raise ValueError('Chemical identity changed')
        if not np.isfinite(out.GetConformer().GetPositions()).all(): raise ValueError('Invalid coordinates')
        w=Chem.SDWriter(str(run/'prepared.sdf')); w.write(out); w.close()
        report['conformers']=energies
        exe=shutil.which('mk_prepare_ligand.py')
        if not exe: raise RuntimeError('Meeko CLI not found')
        cmd=[exe,'-i',str(run/'prepared.sdf'),'-o',str(run/'ligand.pdbqt')]; report['command']=cmd
        with (run/'meeko.log').open('w') as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=120)
        pdbqt=run/'ligand.pdbqt'
        if not pdbqt.is_file() or not pdbqt.stat().st_size: raise ValueError('Missing PDBQT output')
        from vina import Vina
        Vina(cpu=1,verbosity=0).set_ligand_from_file(str(pdbqt))
        report.update(status='PREPARED_REVIEW_REQUIRED',vina_parse=True,meeko=version('meeko'),vina=version('vina'),outputs={f:sha((run/f).read_bytes()) for f in ['prepared.sdf','ligand.pdbqt']})
    except Exception as e: report['error']=str(e)
    finally: (run/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    return run,report
