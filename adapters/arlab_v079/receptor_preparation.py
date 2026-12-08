from pathlib import Path
import hashlib, json, subprocess, shutil, sys, uuid, math
from datetime import datetime, timezone
import gemmi
from collections import Counter

AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())

def inspect(path):
    s=gemmi.read_structure(str(path))
    if not len(s): raise ValueError('No structural model')
    chains=[]; hetero=[]
    for c in s[0]:
        n=sum(r.name in AA and r.het_flag=='A' for r in c)
        if n: chains.append({'chain':c.name,'standard_residues':n})
        for r in c:
            if r.name not in AA or r.het_flag!='A': hetero.append({'chain':c.name,'residue':str(r.seqid),'name':r.name,'atoms':len(r)})
    return s, chains, hetero

def clean(path, chains, output):
    s, available, hetero=inspect(path)
    if not chains or not set(chains)<= {x['chain'] for x in available}: raise ValueError('Select valid protein chains')
    if any(len(c)!=1 or not c.isascii() for c in chains): raise ValueError('PDB output requires single-character ASCII chain IDs; manual mapping required')
    out=gemmi.Structure(); out.name='D10'; model=gemmi.Model('1'); alt=[]; removed=[]; gaps=[]
    for c in s[0]:
        if c.name not in chains: continue
        nc=gemmi.Chain(c.name); previous=None
        for r in c:
            if r.name not in AA or r.het_flag!='A':
                removed.append({'chain':c.name,'residue':str(r.seqid),'name':r.name}); continue
            if previous is not None and r.seqid.num>previous+1: gaps.append({'chain':c.name,'after':previous,'before':r.seqid.num})
            previous=r.seqid.num
            nr=r.clone(); labels=Counter()
            for a in r:
                if a.altloc not in ('\x00',' '): labels[a.altloc]+=a.occ
            chosen=sorted(labels,key=lambda k:(-labels[k],k))[0] if labels else None
            if chosen: alt.append({'chain':c.name,'residue':str(r.seqid),'selected':chosen})
            for i in range(len(nr)-1,-1,-1):
                a=nr[i]
                if a.altloc not in ('\x00',' ',chosen): del nr[i]
                else: a.altloc='\x00'
            if len({a.name for a in nr})!=len(nr): raise ValueError(f'Duplicate atom names: {c.name}:{r.seqid}')
            nc.add_residue(nr)
        if len(nc): model.add_chain(nc)
    if not len(model): raise ValueError('No protein residues retained')
    out.add_model(model); out.write_pdb(str(output))
    return {'models_in_source':len(s),'chains':chains,'removed_nonstandard_or_hetero':removed,'alternate_locations':alt,'numbering_gaps':gaps,'retained_atoms':sum(len(r) for c in model for r in c),'retained_residues':sum(len(c) for c in model)}

def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def prepare(path, chains, root, acknowledged=False):
    if not acknowledged: raise ValueError('Review chain and hetero removal first')
    path=Path(path); run=Path(root)/uuid.uuid4().hex[:12]; run.mkdir(parents=True)
    src=run/('source'+path.suffix.lower()); shutil.copyfile(path,src)
    meta={'status':'FAILED','source':str(path),'sha256':digest(src),'utc':datetime.now(timezone.utc).isoformat(),'chains':chains}
    try:
        meta['cleaning']=clean(src,chains,run/'cleaned.pdb')
        cli=shutil.which('mk_prepare_receptor.py') or str(Path(sys.executable).parent/'mk_prepare_receptor.py')
        cmd=[cli,'--read_pdb','cleaned.pdb','-o','receptor','-p']
        meta['command']=cmd
        from importlib.metadata import version
        meta['meeko_version']=version('meeko')
        result=subprocess.run(cmd,cwd=run,capture_output=True,text=True,timeout=300)
        (run/'meeko.log').write_text(result.stdout+'\n'+result.stderr)
        if result.returncode: raise RuntimeError('Meeko failed; inspect meeko.log. No residues automatically deleted by Meeko.')
        pdbqt=run/'receptor.pdbqt'
        lines=[l for l in pdbqt.read_text().splitlines() if l.startswith(('ATOM  ','HETATM'))]
        if not lines: raise ValueError('No PDBQT atoms')
        for l in lines:
            if not all(math.isfinite(float(v)) for v in [l[30:38],l[38:46],l[46:54],l[70:76]]): raise ValueError('Nonfinite PDBQT values')
        from vina import Vina
        Vina(sf_name='vina',cpu=1,verbosity=0).set_receptor(str(pdbqt))
        meta.update(status='PREPARED_REVIEW_REQUIRED',pdbqt_atoms=len(lines),pdbqt_sha256=digest(pdbqt))
    except Exception as e:
        meta['error']=str(e)
    finally: (run/'manifest.json').write_text(json.dumps(meta,indent=2))
    return run,meta
