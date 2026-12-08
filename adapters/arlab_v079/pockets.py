from pathlib import Path
import csv, json, hashlib, re, subprocess, shutil, uuid
from datetime import datetime, timezone
import numpy as np

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def xyz(lines):
    return np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lines if l.startswith(('ATOM  ','HETATM'))],dtype=float).reshape(-1,3)
def point(v):
    a=np.asarray(v,dtype=float)
    if a.shape!=(3,) or not np.isfinite(a).all(): raise ValueError('Invalid pocket center')
    return a

def parse_p2rank(path):
    out=[]
    with open(path,newline='') as f:
        for raw in csv.DictReader(f):
            r={k.strip():v.strip() for k,v in raw.items()}
            c=point([r['center_'+a] for a in 'xyz'])
            out.append(dict(engine='P2Rank',rank=int(r['rank']),center=c.tolist(),score=float(r['score']),probability=float(r['probability']),residues=r.get('residue_ids','').split()))
    return out

def parse_fpocket(folder):
    folder=Path(folder); info=folder/'protein_info.txt'; out=[]
    parts=re.split(r'(?im)^\s*Pocket\s+(\d+)\s*:',info.read_text())
    for rank,body in zip(parts[1::2],parts[2::2]):
        p=folder/'pockets'/f'pocket{rank}_vert.pqr'; a=xyz(p.read_text().splitlines())
        if not len(a): raise ValueError(f'No alpha spheres: {rank}')
        def metric(name):
            m=re.search(r'^\s*'+name+r'\s*:\s*([-+\d.eE]+)',body,re.M|re.I); return float(m[1]) if m else None
        atoms=folder/'pockets'/f'pocket{rank}_atm.pdb'
        residues=sorted({f'{l[21].strip()}_{l[22:27].strip()}' for l in atoms.read_text().splitlines() if l.startswith(('ATOM  ','HETATM'))}) if atoms.exists() else []
        out.append(dict(engine='fpocket',rank=int(rank),center=point(a.mean(0)).tolist(),score=metric('Score'),druggability=metric('Druggability Score'),volume=metric('Volume'),residues=residues))
    return out

def box(center,size):
    c=point(center); s=float(size)
    if not 1<=s<=40: raise ValueError('Box size outside v075 limits')
    return {**{f'center_{a}':float(v) for a,v in zip('xyz',c)},**{f'size_{a}':s for a in 'xyz'}}

def reference_center(path):
    from rdkit import Chem
    m=Chem.SDMolSupplier(str(path),removeHs=True)[0]
    if m is None or not m.GetNumConformers() or not m.GetConformer().Is3D(): raise ValueError('Invalid reference SDF')
    return point(m.GetConformer().GetPositions().mean(0))

def annotate(rows,ref=None):
    for r in rows:
        r['reference_DCC_A']=float(np.linalg.norm(point(r['center'])-point(ref))) if ref is not None else None
    return rows

def run(root,source,engines,prank='prank',fpocket='fpocket',reference=None):
    source=Path(source); root=Path(root); folder=root/(datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S')+'_'+uuid.uuid4().hex[:8]); folder.mkdir(parents=True)
    report=dict(status='FAILED',source=str(source),source_sha256=sha(source),utc=datetime.now(timezone.utc).isoformat(),runs=[],pockets=[],reference=None)
    try:
        text=source.read_text(); lines=text.splitlines()
        if any(l.startswith('HETATM') for l in lines) or sum(l.startswith('MODEL ') for l in lines)>1: raise ValueError('Use reviewed, single-model protein-only cleaned PDB from D10; no HETATM')
        if not len(xyz(lines)): raise ValueError('No protein atoms')
        shutil.copyfile(source,folder/'protein.pdb')
        ref=reference_center(reference) if reference else None
        if reference: report['reference']=dict(path=str(reference),sha256=sha(reference),center=ref.tolist())
        for engine in engines:
            item=dict(engine=engine,status='FAILED'); report['runs'].append(item)
            try:
                cmd=[fpocket,'-f','protein.pdb'] if engine=='fpocket' else [prank,'predict','-f','protein.pdb','-o','p2rank_out']
                cmd[0]=str(Path(cmd[0]).expanduser().resolve()) if '/' in cmd[0] else (shutil.which(cmd[0]) or cmd[0]); item['command']=cmd
                with (folder/f'{engine}.log').open('w') as f: subprocess.run(cmd,cwd=folder,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=900)
                if engine=='fpocket': rows=parse_fpocket(folder/'protein_out')
                else:
                    files=list((folder/'p2rank_out').rglob('*_predictions.csv'))
                    if len(files)!=1: raise ValueError('Expected one predictions CSV')
                    rows=parse_p2rank(files[0])
                report['pockets'].extend(annotate(rows,ref)); item.update(status='OK',count=len(rows))
            except Exception as e: item['error']=str(e)
        good=sum(r['status']=='OK' for r in report['runs']); report['status']='OK' if good==len(engines) else ('PARTIAL' if good else 'FAILED')
    except Exception as e: report['error']=str(e)
    finally: (folder/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    return folder,report
