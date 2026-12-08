from pathlib import Path
import hashlib,json,math,uuid,shutil,subprocess,re
from datetime import datetime,timezone
from rdkit import Chem
from rdkit.Chem import rdMolAlign
import numpy as np

def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def mols(p):
    ms=list(Chem.SDMolSupplier(str(p)))
    if not ms or any(m is None for m in ms): raise ValueError('Invalid SDF')
    return ms

def checked(run,kind):
    run=Path(run); m=json.loads((run/'manifest.json').read_text()); f=run/f'{kind}.pdbqt'
    expected=m.get('pdbqt_sha256') if kind=='receptor' else m.get('outputs',{}).get(f.name)
    if m.get('status')!='PREPARED_REVIEW_REQUIRED' or not expected or digest(f)!=expected: raise ValueError('Preparation manifest or hash invalid')
    return f,m

def box_check(center,size):
    if len(center)!=3 or len(size)!=3 or not all(math.isfinite(x) for x in [*center,*size]) or not all(1<=x<=40 for x in size): raise ValueError('Box dimensions must be 1–40 Å and finite')

def box_from_reference(path,padding=5):
    m=mols(path)[0]; xyz=m.GetConformer().GetPositions(); lo=xyz.min(0); hi=xyz.max(0)
    return ((lo+hi)/2).tolist(),(hi-lo+2*padding).tolist()

def scores(path):
    rows=re.findall(r'REMARK VINA RESULT:\s+([-\d.]+)\s+([\d.]+)\s+([\d.]+)',Path(path).read_text())
    return [{'pose':i+1,'score':float(a),'rmsd_lb':float(b),'rmsd_ub':float(c)} for i,(a,b,c) in enumerate(rows)]

def rmsd(m,ref):
    if Chem.MolToInchiKey(m)!=Chem.MolToInchiKey(ref): raise ValueError('Reference identity mismatch')
    return rdMolAlign.CalcRMS(Chem.RemoveHs(m),Chem.RemoveHs(ref))

def dock(root,receptor,ligand,center,size,review,approved=False,reference=None,protein=None,seed=42,exhaustiveness=32,cpu=8):
    if not approved or not review.strip(): raise ValueError('Explicit site review required')
    box_check(center,size)
    if not (1<=cpu<=32 and 1<=exhaustiveness<=128 and 1<=seed<=2147483647): raise ValueError('Invalid settings')
    run=Path(root)/uuid.uuid4().hex[:16]; run.mkdir(parents=True)
    meta=dict(status='FAILED',utc=datetime.now(timezone.utc).isoformat(),center=center,size=size,review=review,seed=seed,cpu=cpu,exhaustiveness=exhaustiveness,inputs={},interpretation='Exploratory scoring; not measured affinity or efficacy')
    try:
        for src,name in [(receptor,'receptor.pdbqt'),(ligand,'ligand.pdbqt'),(reference,'reference.sdf'),(protein,'protein.pdb')]:
            if src is not None:
                shutil.copyfile(src,run/name); meta['inputs'][name]={'source':str(src),'sha256':digest(run/name)}
        # Ensure box intersects receptor coordinates, without claiming pocket suitability.
        xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in (run/'receptor.pdbqt').read_text().splitlines() if l.startswith(('ATOM  ','HETATM'))])
        if not len(xyz) or not np.any(np.all(abs(xyz-np.array(center))<=np.array(size)/2,axis=1)): raise ValueError('Search box contains no receptor atoms')
        from vina import Vina
        from importlib.metadata import version
        meta['vina_version']=version('vina'); v=Vina(sf_name='vina',cpu=cpu,seed=seed,verbosity=0)
        v.set_receptor(str(run/'receptor.pdbqt')); v.set_ligand_from_file(str(run/'ligand.pdbqt'))
        v.compute_vina_maps(center=center,box_size=size); v.dock(exhaustiveness=exhaustiveness,n_poses=9); v.write_poses(str(run/'poses.pdbqt'),n_poses=9,overwrite=True)
        exe=shutil.which('mk_export.py')
        if not exe: raise RuntimeError('mk_export.py missing')
        with (run/'export.log').open('w') as log: subprocess.run([exe,str(run/'poses.pdbqt'),'-s',str(run/'poses.sdf')],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=120)
        ms=mols(run/'poses.sdf'); rows=scores(run/'poses.pdbqt')
        if len(rows)!=len(ms): raise ValueError('Pose count mismatch')
        if reference:
            ref=mols(run/'reference.sdf')[0]
            for row,m in zip(rows,ms): row['reference_rmsd_A']=rmsd(m,ref)
        meta.update(status='DOCKING_COMPLETED',results=rows,outputs={n:digest(run/n) for n in ['poses.pdbqt','poses.sdf']})
    except Exception as e: meta['error']=str(e)
    finally: (run/'manifest.json').write_text(json.dumps(meta,indent=2,allow_nan=False))
    return run,meta
