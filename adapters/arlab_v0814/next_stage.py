"""Reviewed alternative poses, blinded redocking selection, and exact historical replay."""
from pathlib import Path
import csv, io, json, math, uuid, urllib.request, fcntl
from datetime import datetime, timezone
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from base_md import sha, save, validate
from ligand import load_pose
from workflow import read_run
from loop import health


def new_run(root):
    p=Path(root)/uuid.uuid4().hex[:16]; p.mkdir(parents=True); return p


def key(m):
    return Chem.MolToSmiles(Chem.RemoveHs(m),isomericSmiles=True)


def rmsd(a,b):
    if key(a)!=key(b): raise ValueError('Different ligand chemistry')
    return float(rdMolAlign.CalcRMS(Chem.RemoveHs(a),Chem.RemoveHs(b)))


def catalog(paths, protein_hash=None, ligand_key=None, previous=None, separation=2.):
    rows=[]; rejected=[]
    for p in sorted(set(Path(x).resolve() for x in paths)):
        try:
            m=json.loads((p/'manifest.json').read_text()); ph=sha(p/'protein.pdb')
            if protein_hash and ph!=protein_hash: raise ValueError('Different receptor coordinates/file')
            if not 1<=len(m['results'])<=100: raise ValueError('Invalid pose count')
            local=[]
            for i,r in enumerate(m['results'],1):
                if r['pose']!=i or not math.isfinite(float(r['score'])): raise ValueError('Invalid pose rank/score')
                _,mol,_=load_pose(p,i)
                if ligand_key and key(mol)!=ligand_key: raise ValueError('Different ligand chemistry')
                if not mol.GetConformer().Is3D() or not np.isfinite(mol.GetConformer().GetPositions()).all(): raise ValueError('Invalid coordinates')
                dist=rmsd(mol,previous) if previous is not None else None
                if dist is not None and dist<separation: continue
                local.append({'id':p.name+':'+str(i),'run':str(p),'pose':i,'score':float(r['score']),'distance_from_previous_A':dist,'center':mol.GetConformer().GetPositions().mean(0).tolist(),'manifest_sha256':sha(p/'manifest.json'),'protein_sha256':ph,'ligand_key':key(mol)})
            rows.extend(local)
        except Exception as e: rejected.append({'run':str(p),'reason':str(e)})
    if len({r['id'] for r in rows})!=len(rows): raise ValueError('Duplicate candidate IDs')
    return sorted(rows,key=lambda r:(r['score'],r['id'])),rejected


def select(rows,model,out):
    if not rows or len(rows)>100: raise ValueError('Select 1–100 candidates')
    if model not in health(): raise ValueError('Model not installed in Ollama')
    ids=[r['id'] for r in rows]; public=[{k:r[k] for k in ('id','score','distance_from_previous_A','center')} for r in rows]
    schema={'type':'object','required':['candidate_id','rationale'],'additionalProperties':False,'properties':{'candidate_id':{'type':'string','enum':ids+['STOP']},'rationale':{'type':'string'}}}
    body={'model':model,'stream':False,'keep_alive':0,'format':schema,'options':{'temperature':0},'messages':[{'role':'system','content':'Choose one candidate or STOP. Use only supplied data. Score is not affinity; geometry is not experimental evidence. No arbitrary commands. Explain in Traditional Chinese.'},{'role':'user','content':json.dumps(public,allow_nan=False)}]}
    save(out/'request.json',body)
    req=urllib.request.Request('http://127.0.0.1:11434/api/chat',data=json.dumps(body).encode(),headers={'Content-Type':'application/json'})
    with urllib.request.urlopen(req,timeout=300) as f: raw=json.load(f)
    save(out/'response.json',raw); d=json.loads(raw['message']['content']); check_decision(d,ids); save(out/'decision.json',d); return d


def check_decision(d,ids):
    if not isinstance(d,dict) or set(d)!= {'candidate_id','rationale'} or d['candidate_id'] not in [*ids,'STOP'] or not isinstance(d['rationale'],str) or not d['rationale'].strip(): raise ValueError('Invalid candidate decision')
    return d


def execute(parent,row,root,steps,interval,seed,approved):
    if approved is not True: raise ValueError('Scientific approval required')
    parent=Path(parent); m=read_run(parent); p=Path(row['run']); old=Chem.SDMolSupplier(str(parent/'source_ligand.sdf'),removeHs=False)[0]
    if sha(p/'manifest.json')!=row['manifest_sha256']: raise ValueError('Candidate changed')
    protein,mol,_=load_pose(p,row['pose'])
    if sha(protein)!=m['outputs']['source.pdb'] or key(mol)!=key(old) or rmsd(mol,old)<2.: raise ValueError('Not a compatible alternative pose')
    c=dict(m['config'],steps=steps,interval=interval,seed=seed,reviewed=True,parameterize_only=False); validate(c)
    from complex_md import run
    root=Path(root); root.mkdir(parents=True,exist_ok=True)
    with (root/'.v090_gpu.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return run(protein,mol,root,c,{'alternative_to':str(parent.resolve()),'parent_manifest_sha256':sha(parent/'manifest.json'),'dock_run':str(p),'pose':row['pose'],'dock_manifest_sha256':row['manifest_sha256']})


def benchmark(paths, reference, approved, out, model=None, k=3):
    if approved is not True: raise ValueError('Confirm same receptor frame and experimental reference')
    if not 1<=k<=10: raise ValueError('Invalid k')
    ref=Chem.SDMolSupplier(str(reference),removeHs=False)[0]
    if ref is None or not ref.GetConformer().Is3D(): raise ValueError('Invalid reference')
    paths=list(paths)
    if not paths: raise ValueError('No runs')
    rows,bad=catalog(paths,protein_hash=sha(Path(paths[0])/'protein.pdb'),ligand_key=key(ref))
    if bad or not rows or len(rows)>100: raise ValueError('Invalid benchmark candidates: '+str(bad))
    d=select(rows,model,out) if model else None # reference coordinates and RMSD not in prompt
    results=[]
    for r in rows:
        if sha(Path(r['run'])/'manifest.json')!=r['manifest_sha256']: raise ValueError('Candidate changed during evaluation')
        _,mol,_=load_pose(r['run'],r['pose']); results.append(dict(r,reference_rmsd_A=rmsd(mol,ref)))
    report={'scope':'one receptor/ligand case; retrospective redocking; not generalization','reference_sha256':sha(reference),'threshold_A':2.,'top1_success':results[0]['reference_rmsd_A']<=2,'topk_success':any(r['reference_rmsd_A']<=2 for r in results[:k]),'k':k,'oracle_min_rmsd_A':min(r['reference_rmsd_A'] for r in results),'ai_decision':d,'ai_rmsd_A':next((r['reference_rmsd_A'] for r in results if d and r['id']==d['candidate_id']),None),'rows':results}
    save(out/'benchmark.json',report); return report

FIELDS=['record_id','study_id','source_locator','compound','cell_type','species','condition_id','endpoint','unit','value','data_kind','split']
MATCH=['compound','cell_type','species','condition_id','endpoint','unit']

def parse_history(text):
    reader=csv.DictReader(io.StringIO(text)); rows=list(reader)
    if reader.fieldnames!=FIELDS or not rows or len(rows)>100000: raise ValueError('Use exact CSV template; 1–100000 rows')
    ids=set(); splits={}
    for r in rows:
        if set(r)!=set(FIELDS) or any(not isinstance(v,str) or not v.strip() for v in r.values()): raise ValueError('Missing field')
        if r['record_id'] in ids: raise ValueError('Duplicate record ID')
        ids.add(r['record_id']); v=float(r['value'])
        if not math.isfinite(v) or r['data_kind'] not in ('observed','synthetic_demo') or r['split'] not in ('development','holdout'): raise ValueError('Invalid value/kind/split')
        if r['study_id'] in splits and splits[r['study_id']]!=r['split']: raise ValueError('Study leakage across splits')
        splits[r['study_id']]=r['split']; r['value']=v
    return rows

def import_history(text,out):
    rows=parse_history(text)
    (out/'source.csv').write_text(text); save(out/'dataset.json',{'source_sha256':sha(out/'source.csv'),'rows':rows,'scope':'user-transcribed data; provenance not independently verified'}); return rows


def replay(dataset,query,split,kind,out):
    if set(query)!=set(MATCH) or split not in ('development','holdout') or kind not in ('observed','synthetic_demo'): raise ValueError('Invalid replay request')
    d=json.loads((dataset/'dataset.json').read_text())
    if sha(dataset/'source.csv')!=d['source_sha256']: raise ValueError('Dataset source changed')
    original=parse_history((dataset/'source.csv').read_text())
    if original!=d['rows']: raise ValueError('Dataset index differs from original CSV')
    rows=[r for r in original if r['split']==split and r['data_kind']==kind and all(r[k]==query[k] for k in MATCH)]
    report={'query':query,'split':split,'data_kind':kind,'dataset_sha256':sha(dataset/'dataset.json'),'status':'MATCHED' if rows else 'NO_MATCH','records':rows,'scope':'exact historical lookup only; no interpolation, new experiment or predicted efficacy'}
    save(out/'replay.json',report); return report
