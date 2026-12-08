"""PubChem PUG-REST retrieval with explicit identity and provenance checks."""
from pathlib import Path
from urllib.parse import quote
from datetime import datetime, timezone
import hashlib, json, re, time, io, os, tempfile
import requests
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

BASE = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound'
PROPS = 'Title,MolecularFormula,MolecularWeight,SMILES,ConnectivitySMILES,InChIKey,IUPACName,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,Charge'

class NotFound(ValueError): pass

def fetch(url):
    for attempt in range(3):
        r = requests.get(url, timeout=(10,60), headers={'User-Agent':'ARLab-D09/1.0'})
        if r.status_code == 404: raise NotFound('PubChem record or requested conformer not found')
        if r.status_code in (429,500,502,503,504) and attempt < 2:
            time.sleep(2 ** attempt); continue
        r.raise_for_status()
        return r.content

def cid_value(value):
    s = str(value).strip()
    if not re.fullmatch(r'[1-9][0-9]{0,11}', s): raise ValueError('Invalid positive CID')
    return int(s)

def search(mode, term, limit=15):
    term = term.strip()
    if not term or len(term)>300: raise ValueError('Enter a valid search term')
    if mode == 'CID': ids = [cid_value(term)]
    else:
        ns = {'Name':'name','InChIKey':'inchikey'}.get(mode)
        if not ns: raise ValueError('Unknown search mode')
        if mode=='InChIKey' and not re.fullmatch(r'[A-Z]{14}-[A-Z]{10}-[A-Z]',term.upper()): raise ValueError('Invalid InChIKey')
        if mode=='InChIKey': term=term.upper()
        try: ids = json.loads(fetch(f'{BASE}/{ns}/{quote(term,safe="")}/cids/JSON'))['IdentifierList']['CID']
        except NotFound: return [], 0
    ids = list(dict.fromkeys(cid_value(x) for x in ids))
    if not ids: return [],0
    try: rows = json.loads(fetch(f'{BASE}/cid/{",".join(map(str,ids[:limit]))}/property/{PROPS}/JSON'))['PropertyTable']['Properties']
    except NotFound: return [],len(ids)
    if any(cid_value(r['CID']) not in ids[:limit] for r in rows): raise ValueError('Unexpected CID in property response')
    return rows,len(ids)

def parse_sdf(data, expected, kind):
    mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(data),removeHs=False))
    if len(mols)!=1 or mols[0] is None: raise ValueError('Expected one valid SDF molecule')
    m=mols[0]
    key=Chem.MolToInchiKey(Chem.RemoveHs(m))
    if not expected.get('InChIKey') or key!=expected['InChIKey']: raise ValueError(f'Identity mismatch: {key} vs {expected.get("InChIKey")}')
    if m.HasProp('PUBCHEM_COMPOUND_CID') and cid_value(m.GetProp('PUBCHEM_COMPOUND_CID'))!=cid_value(expected['CID']): raise ValueError('SDF CID mismatch')
    if not m.GetNumConformers(): raise ValueError('Missing coordinates')
    if kind=='3d' and not m.GetConformer().Is3D(): raise ValueError('3D coordinates not present')
    return m

def atomic_write(path, data):
    fd,tmp=tempfile.mkstemp(dir=path.parent)
    try:
        with os.fdopen(fd,'wb') as f: f.write(data)
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp): os.unlink(tmp)

def retrieve(root, expected, kind):
    cid=cid_value(expected['CID'])
    if kind not in ('2d','3d'): raise ValueError('Invalid record type')
    folder=Path(root)/str(cid); folder.mkdir(parents=True,exist_ok=True)
    path=folder/f'{cid}_{kind}.sdf'; manifest=folder/f'{kind}_manifest.json'
    url=f'{BASE}/cid/{cid}/SDF?record_type={kind}'
    if path.exists() and manifest.exists():
        try:
            data=path.read_bytes(); meta=json.loads(manifest.read_text())
            if meta['sha256']==hashlib.sha256(data).hexdigest() and meta['source_url']==url:
                return path,parse_sdf(data,expected,kind),meta,True
        except (ValueError,KeyError,OSError): pass
    data=fetch(url); mol=parse_sdf(data,expected,kind)
    meta={'cid':cid,'record_type':kind,'source_url':url,'retrieved_utc':datetime.now(timezone.utc).isoformat(),'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data),'identity_check':'InChIKey exact match','properties':expected,'rdkit_formula':rdMolDescriptors.CalcMolFormula(mol),'coordinate_source':'PubChem computed conformer' if kind=='3d' else 'PubChem 2D record'}
    atomic_write(path,data); atomic_write(manifest,json.dumps(meta,indent=2).encode())
    return path,mol,meta,False
