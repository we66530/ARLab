"""ARLab v0.8.0: explicit-solvent protein-only MD; no ligand parameterization."""
import argparse, hashlib, json, math, random, shutil, time, uuid
from pathlib import Path
from datetime import datetime, timezone

AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
FF=['amber14-all.xml','amber14/tip3p.xml']
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()
def save(p,d):
    p=Path(p); tmp=p.with_suffix('.tmp'); tmp.write_text(json.dumps(d,indent=2,allow_nan=False)); tmp.replace(p)
def validate(c):
    for k,lo,hi in [('temperature',280,330),('padding',1.1,3),('salt',0,0.3),('timestep',1,2)]:
        v=c[k]
        if not math.isfinite(v) or not lo<=v<=hi: raise ValueError(f'Invalid {k}')
    for k,lo,hi in [('nvt',100,500000),('npt',100,500000),('steps',100,5000000),('interval',1,100000),('seed',1,2147483646)]:
        v=c[k]
        if type(v) is not int or not lo<=v<=hi: raise ValueError(f'Invalid {k}')
    if c['steps']%c['interval'] or c['steps']//c['interval']>10000: raise ValueError('Production steps must be divisible by interval; maximum 10000 frames')
    if c['platform'] not in ('CUDA','CPU'): raise ValueError('Select CUDA or CPU explicitly')
    if c.get('reviewed') is not True: raise ValueError('Explicit scientific review required')
    return c

def inspect_pdb(path):
    """Inspect first MODEL only. Do not silently strip heterogens or alternate positions."""
    residues={}; hetero=set(); alt=set(); models=0; atoms=0
    for l in Path(path).read_text().splitlines():
        if l.startswith('MODEL'): models+=1; continue
        if l.startswith('ENDMDL'): break
        if l.startswith(('ATOM  ','HETATM')):
            if len(l)<54: raise ValueError('Truncated PDB atom record')
            if not all(math.isfinite(float(l[a:b])) for a,b in [(30,38),(38,46),(46,54)]): raise ValueError('Nonfinite PDB coordinates')
            name=l[17:20].strip(); key=(l[21:22],l[22:27].strip(),name)
            if l.startswith('HETATM') or name not in AA: hetero.add(key)
            if l[16:17]!=' ': alt.add(key)
            residues.setdefault(key,set()).add(l[12:16].strip()); atoms+=1
    if not atoms: raise ValueError('No atoms in PDB')
    return {'atoms':atoms,'residues':len(residues),'chains':sorted({k[0] for k in residues}),'hetero_or_nonstandard':sorted(hetero),'alternate_locations':sorted(alt),'missing_backbone':[k for k,a in residues.items() if not {'N','CA','C','O'}<=a], 'model_policy':'first model only'}

def validate_input(info):
    if info['hetero_or_nonstandard']: raise ValueError('Nonstandard or HETATM residues present; use reviewed D10 cleaned.pdb. No automatic stripping.')
    if info['alternate_locations']: raise ValueError('Resolve alternate locations using D10 first')
    if info['missing_backbone']: raise ValueError('Missing backbone atoms; manual structural repair required')

