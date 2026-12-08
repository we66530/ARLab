from pathlib import Path
import json, math, uuid, shutil
import numpy as np
from engine import digest, checked, dock


def rank_pockets(rows, threshold=4.0):
    if not math.isfinite(threshold) or not 0 < threshold <= 10: raise ValueError('Invalid matching distance')
    groups={'fpocket':[], 'P2Rank':[]}; seen=set()
    for row in rows:
        r=dict(row); e=r['engine']; n=int(r['rank']); c=np.asarray(r['center'],float)
        if e not in groups or n<1 or (e,n) in seen or c.shape!=(3,) or not np.isfinite(c).all(): raise ValueError('Invalid or duplicate pocket')
        seen.add((e,n)); r['rank']=n; r['center']=c.tolist(); groups[e].append(r)
    a,b=groups.values(); edges=[]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            d=float(np.linalg.norm(np.array(x['center'])-y['center']))
            if d<=threshold: edges.append((d,x['rank'],y['rank'],i,j))
    used_a=set(); used_b=set(); out=[]
    def add(members,d=None):
        center=np.mean([m['center'] for m in members],axis=0).tolist()
        rsets=[set(m.get('residues') or []) for m in members]
        overlap=(len(rsets[0]&rsets[1])/len(rsets[0]|rsets[1])) if len(rsets)==2 and all(rsets) else None
        out.append(dict(members=members,center=center,support=len(members),distance_A=d,residue_label_jaccard=overlap,rank_score=sum(1/(60+m['rank']) for m in members)))
    for d,_,__,i,j in sorted(edges):
        if i not in used_a and j not in used_b: add([a[i],b[j]],d); used_a.add(i); used_b.add(j)
    for i,x in enumerate(a):
        if i not in used_a: add([x])
    for j,y in enumerate(b):
        if j not in used_b: add([y])
    out.sort(key=lambda r:(-r['support'],-r['rank_score'],r['distance_A'] or 0,[(m['engine'],m['rank']) for m in r['members']]))
    for i,r in enumerate(out,1): r['id']=f'C{i:03d}'
    return out


def load_report(folder):
    folder=Path(folder); r=json.loads((folder/'report.json').read_text()); p=folder/'protein.pdb'
    if r['status'] not in ('OK','PARTIAL') or digest(p)!=r['source_sha256']: raise ValueError('Prediction source hash/status mismatch')
    if not r['pockets']: raise ValueError('No pockets')
    return p,r


def heavy_coords(path, pdbqt=False):
    out=[]
    for l in Path(path).read_text().splitlines():
        if not l.startswith(('ATOM  ','HETATM')): continue
        atom=l[12:16].strip(); element=l[76:78].strip() if not pdbqt else l.split()[-1]
        if element in ('H','D','HD','HS') or (not element and atom.lstrip('0123456789').startswith('H')): continue
        out.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    a=np.array(out,float)
    if not len(a) or not np.isfinite(a).all(): raise ValueError('Invalid heavy atom coordinates')
    return a


def frame_check(protein,receptor,tol=.05):
    # Verify both directions, not just box intersection. No coordinate fitting.
    a=heavy_coords(protein); b=heavy_coords(receptor,True)
    def max_nearest(x,y):
        return max(float(np.sqrt(((block[:,None,:]-y[None,:,:])**2).sum(2).min(1)).max()) for block in np.array_split(x,max(1,math.ceil(len(x)/128))))
    if len(a)!=len(b): raise ValueError(f'Heavy atom count mismatch: {len(a)} vs {len(b)}; use identical prepared receptor')
    d=max(max_nearest(a,b),max_nearest(b,a))
    if d>tol: raise ValueError(f'Receptor coordinate mismatch ({d:.3f} Å)')
    return d


def batch(root,folder,receptor,ligand,candidates,edge,review,approved,reference=None,cpu=8,exhaustiveness=32,seed=42,dock_fn=dock):
    if not approved or not review.strip(): raise ValueError('Review required')
    if not 12<=edge<=40 or not 1<=len(candidates)<=10: raise ValueError('Select 1–10 pockets, edge 12–40 Å')
    protein,report=load_report(folder); deviation=frame_check(protein,receptor)
    root=Path(root)/uuid.uuid4().hex[:16]; root.mkdir(parents=True)
    for src,name in [(protein,'protein.pdb'),(receptor,'receptor.pdbqt'),(ligand,'ligand.pdbqt'),(Path(folder)/'report.json','pocket_report.json'),(reference,'reference.sdf')]:
        if src is not None: shutil.copyfile(src,root/name)
    meta=dict(status='RUNNING',source_run=str(folder),review=review,box_edge=edge,seed=seed,cpu=cpu,exhaustiveness=exhaustiveness,frame_max_deviation_A=deviation,inputs={p.name:digest(p) for p in root.iterdir()},candidates=candidates,results=[])
    def save():
        tmp=root/'batch.tmp'; tmp.write_text(json.dumps(meta,indent=2,allow_nan=False)); tmp.replace(root/'batch.json')
    save()
    for c in candidates:
        item={'id':c['id'],'center':c['center'],'status':'FAILED'}
        try:
            run,m=dock_fn(root/'runs',root/'receptor.pdbqt',root/'ligand.pdbqt',c['center'],[edge]*3,review,True,root/'reference.sdf' if reference else None,root/'protein.pdb',seed,exhaustiveness,cpu)
            item.update(status=m['status'],run=str(run),error=m.get('error'))
            if m['status']=='DOCKING_COMPLETED':
                best=min(m['results'],key=lambda x:x['score']); item.update(best_score=best['score'],best_pose=best['pose'],reference_rmsd_A=best.get('reference_rmsd_A'),pose_count=len(m['results']))
        except Exception as e: item['error']=str(e)
        meta['results'].append(item); save()
    n=sum(x['status']=='DOCKING_COMPLETED' for x in meta['results']); meta['status']='COMPLETED' if n==len(candidates) else ('PARTIAL' if n else 'FAILED'); save(); return root,meta
