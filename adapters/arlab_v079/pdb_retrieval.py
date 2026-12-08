import re, json, hashlib, os, tempfile
from pathlib import Path
from datetime import datetime, timezone
import requests
import gemmi

SEARCH='https://search.rcsb.org/rcsbsearch/v2/query'
DATA='https://data.rcsb.org/rest/v1/core'
ATTR={'Gene':'rcsb_entity_source_organism.rcsb_gene_name.value','UniProt':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','Protein':'rcsb_polymer_entity.pdbx_description'}

def get_json(url):
    r=requests.get(url,timeout=35); r.raise_for_status(); return r.json()

def terminal(attr,value,op='exact_match'):
    return {'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':op,'value':value}}

def search(term,mode='Protein',human=True,limit=15):
    term=term.strip()
    if not term: raise ValueError('Empty query')
    if mode=='PDB ID':
        if not re.fullmatch(r'[0-9][A-Za-z0-9]{3}',term): raise ValueError('Expected four-character PDB ID')
        entry=get_json(f'{DATA}/entry/{term.upper()}')
        return [f'{term.upper()}_{x}' for x in entry['rcsb_entry_container_identifiers']['polymer_entity_ids']],None
    q=terminal(ATTR[mode],term,'contains_words' if mode=='Protein' else 'exact_match')
    if human:
        q={'type':'group','logical_operator':'and','nodes':[q,terminal('rcsb_entity_source_organism.ncbi_scientific_name','Homo sapiens')]}
    payload={'query':q,'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':int(limit)},'results_content_type':['experimental']}}
    r=requests.post(SEARCH,json=payload,timeout=45)
    if r.status_code==204: return [],payload
    r.raise_for_status(); return [x['identifier'] for x in r.json().get('result_set',[])],payload

def metadata(identifier):
    pdb,entity=identifier.split('_'); e=get_json(f'{DATA}/entry/{pdb}'); p=get_json(f'{DATA}/polymer_entity/{pdb}/{entity}')
    ids=p.get('rcsb_polymer_entity_container_identifiers',{}); info=e.get('rcsb_entry_info',{}); res=info.get('resolution_combined') or []
    return {'entity':identifier,'pdb':pdb,'title':e.get('struct',{}).get('title'),'protein':p.get('rcsb_polymer_entity',{}).get('pdbx_description'),'organisms':', '.join(str(x.get('ncbi_scientific_name','')) for x in p.get('rcsb_entity_source_organism',[])),'chains':', '.join(ids.get('auth_asym_ids') or []),'accessions':', '.join(str(x.get('database_accession','')) for x in ids.get('reference_sequence_identifiers',[])),'length':p.get('entity_poly',{}).get('rcsb_sample_sequence_length'),'method':', '.join(x.get('method','') for x in e.get('exptl',[])),'resolution_A':min(res) if res else None,'entry_ligand_count':info.get('nonpolymer_entity_count'),'raw_entry':e,'raw_entity':p}

def save_structure(pdb,root,fmt='cif'):
    if not re.fullmatch(r'[0-9][A-Z0-9]{3}',pdb) or fmt not in ('cif','pdb'): raise ValueError('Invalid ID or format')
    root=Path(root)/pdb; root.mkdir(parents=True,exist_ok=True); path=root/f'{pdb}.{fmt}'; manifest=root/f'{fmt}_manifest.json'; url=f'https://files.rcsb.org/download/{pdb}.{fmt}'
    if path.exists() and manifest.exists():
        m=json.loads(manifest.read_text()); b=path.read_bytes()
        if m.get('sha256')==hashlib.sha256(b).hexdigest() and m.get('source')==url: return path,m
    r=requests.get(url,timeout=90); r.raise_for_status(); b=r.content
    fd,tmp=tempfile.mkstemp(suffix='.'+fmt,dir=root); os.close(fd)
    try:
        Path(tmp).write_bytes(b); s=gemmi.read_structure(tmp)
        if not len(s) or not any(len(c) for c in s[0]): raise ValueError('No coordinates')
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp): os.unlink(tmp)
    m={'pdb':pdb,'format':fmt,'source':url,'retrieved_utc':datetime.now(timezone.utc).isoformat(),'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
    manifest.write_text(json.dumps(m,indent=2)); return path,m
