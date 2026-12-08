import re, json, hashlib
from pathlib import Path
from datetime import datetime, timezone
import requests

def get_json(url):
    r=requests.get(url, timeout=35, headers={'Accept':'application/json'}); r.raise_for_status(); return r.json()

def features(record, accession):
    if record.get('primaryAccession') != accession: raise ValueError('Unexpected UniProt accession')
    n=int(record['sequence']['length']); rows=[]
    for f in record.get('features',[]):
        if f.get('type') not in ('Domain','Repeat','Region'): continue
        loc=f.get('location',{}); a=loc.get('start',{}); b=loc.get('end',{})
        if a.get('modifier','EXACT')!='EXACT' or b.get('modifier','EXACT')!='EXACT': continue
        lo,hi=a.get('value'),b.get('value')
        if isinstance(lo,int) and isinstance(hi,int) and 1<=lo<=hi<=n:
            rows.append({'feature':f['description'] if 'description' in f else f['type'],'type':f['type'],'start':lo,'end':hi})
    return n,rows

def segments(raw,pdb,accession,n):
    entry=raw.get(pdb.lower(),{}).get('UniProt',{}); rows=[]
    for m in entry.get(accession,{}).get('mappings',[]):
        a,b=m.get('unp_start'),m.get('unp_end')
        if not isinstance(a,int) or not isinstance(b,int) or not 1<=a<=b<=n: raise ValueError('Invalid mapping interval')
        rows.append({'pdb':pdb.upper(),'chain':str(m.get('chain_id','')),'label_chain':str(m.get('struct_asym_id','')),'entity':str(m.get('entity_id','')),'start':a,'end':b,'pdb_start':m.get('start',{}),'pdb_end':m.get('end',{})})
    return rows

def coverage(rows,regions):
    groups={}
    for r in rows: groups.setdefault((r['pdb'],r['chain'],r['label_chain'],r['entity']),set()).update(range(r['start'],r['end']+1))
    out=[]
    for (p,c,l,e),positions in groups.items():
        for f in regions:
            a,b=f['start'],f['end']; overlap=len(positions.intersection(range(a,b+1)))
            out.append({'pdb':p,'chain':c,'label_chain':l,'entity':e,'feature':f['feature'],'start':a,'end':b,'mapped_positions':overlap,'coverage_pct':round(100*overlap/(b-a+1),2)})
    return out

def run(accession,pdb_ids,root,custom=None):
    accession=accession.strip().upper(); ids=list(dict.fromkeys(p.upper() for p in pdb_ids))
    if not re.fullmatch(r'[A-Z0-9]{6,10}',accession) or not ids or len(ids)>20 or any(not re.fullmatch(r'[0-9][A-Z0-9]{3}',p) for p in ids): raise ValueError('Invalid accession or PDB IDs (max 20)')
    u=f'https://rest.uniprot.org/uniprotkb/{accession}.json'; record=get_json(u); n,regions=features(record,accession)
    if custom:
        a,b=custom
        if not 1<=a<=b<=n: raise ValueError('Custom interval outside sequence')
        regions.append({'feature':'User hypothesis interval','type':'Manual','start':a,'end':b})
    folder=Path(root)/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ'); folder.mkdir(parents=True)
    rawfiles={}; urls=[u]; allrows=[]; errors={}; no_mapping=[]
    def save(name,obj):
        p=folder/name; p.write_text(json.dumps(obj,indent=2,ensure_ascii=False)); rawfiles[name]=hashlib.sha256(p.read_bytes()).hexdigest()
    save('uniprot.json',record)
    for p in ids:
        url=f'https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{p.lower()}'; urls.append(url)
        try:
            raw=get_json(url); save(f'{p}_sifts.json',raw); rr=segments(raw,p,accession,n); allrows.extend(rr)
            if not rr: no_mapping.append(p)
        except Exception as exc: errors[p]=str(exc)
    result={'accession':accession,'sequence_length':n,'features':regions,'segments':allrows,'coverage':coverage(allrows,regions),'errors':errors,'no_exact_accession_mapping':no_mapping,'sources':urls,'raw_sha256':rawfiles,'created_utc':datetime.now(timezone.utc).isoformat(),'coverage_definition':'Union of SIFTS mapped UniProt intervals per chain; not observed-atom coverage or proof of binding.','status':'PARTIAL' if errors or no_mapping else 'MAPPED'}
    save('mapping_report.json',result); return folder,result
