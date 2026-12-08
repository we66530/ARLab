from pathlib import Path
import hashlib, json, shutil, subprocess, uuid, xml.etree.ElementTree as ET
from datetime import datetime, timezone
from rdkit import Chem
import numpy as np

TYPES={'hydrophobic_interaction','hydrogen_bond','water_bridge','salt_bridge','pi_stack','pi_cation_interaction','halogen_bond','metal_complex'}
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def verify(p,h):
    if not h or sha(p)!=h: raise ValueError(f'Hash mismatch: {p}')
def load_run(run):
    run=Path(run); m=json.loads((run/'manifest.json').read_text())
    if m['status']!='DOCKING_COMPLETED': raise ValueError('Incomplete docking run')
    for n in ['protein.pdb','receptor.pdbqt','ligand.pdbqt']:
        verify(run/n,m['inputs'][n]['sha256'])
    for n in ['poses.sdf','poses.pdbqt']: verify(run/n,m['outputs'][n])
    ms=list(Chem.SDMolSupplier(str(run/'poses.sdf')))
    if not ms or any(x is None for x in ms) or len(ms)!=len(m['results']): raise ValueError('Pose count mismatch')
    if [r['pose'] for r in m['results']]!=list(range(1,len(ms)+1)): raise ValueError('Unexpected pose numbering')
    keys={Chem.MolToInchiKey(x) for x in ms}
    if len(keys)!=1 or not next(iter(keys)): raise ValueError('Pose identity mismatch')
    return m,ms

def complex_pdb(protein,mol):
    # Preserve coordinates and residue numbering. Reject ambiguous structures rather than silently repair.
    lines=Path(protein).read_text().splitlines(); atoms=[l for l in lines if l.startswith(('ATOM  ','HETATM'))]
    if not atoms or sum(l.startswith('MODEL ') for l in lines)>1: raise ValueError('Single-model receptor required')
    if any(l.startswith('HETATM') for l in atoms): raise ValueError('This version requires protein-only ATOM receptor; cofactors need explicit support')
    if any(l[16:17] not in (' ','') or l[26:27] not in (' ','') for l in atoms): raise ValueError('Resolve alternate locations and insertion codes first')
    if any(not l[21:22].strip() for l in atoms): raise ValueError('Explicit chain IDs required')
    chain=next((c for c in 'ZYXWVUTSRQPONMLKJIHGFEDCBA' if c not in {l[21] for l in atoms}),None)
    if chain is None: raise ValueError('No unused chain')
    mol=Chem.RemoveHs(mol)
    if len(Chem.GetMolFrags(mol))!=1 or not mol.GetNumConformers() or not mol.GetConformer().Is3D() or not np.isfinite(mol.GetConformer().GetPositions()).all(): raise ValueError('Single finite 3D ligand required')
    # PLIP protonates its input; retain heavy atoms and explicit ligand connectivity.
    atoms=[l for l in atoms if l[76:78].strip() not in ('H','D') and not (not l[76:78].strip() and l[12:16].strip().lstrip('0123456789').startswith('H'))]
    if len(atoms)+mol.GetNumAtoms()>99998: raise ValueError('PDB serial limit')
    out=[l[:6]+f'{i:5d}'+l[11:] for i,l in enumerate(atoms,1)]
    offset=len(out); out.append('TER')
    for l in Chem.MolToPDBBlock(mol).splitlines():
        if l.startswith(('ATOM  ','HETATM')): out.append('HETATM'+f'{int(l[6:11])+offset:5d}'+l[11:17]+'LIG'+' '+chain+f'{1:4d}'+' '+l[27:])
        elif l.startswith('CONECT'):
            ids=[int(l[i:i+5])+offset for i in range(6,len(l),5) if l[i:i+5].strip()]; out.append('CONECT'+''.join(f'{n:5d}' for n in ids))
    return '\n'.join(out+['END','']),chain

def parse_xml(path,chain):
    root=ET.parse(path).getroot(); sites=[]
    for s in root.findall('.//bindingsite'):
        i=s.find('identifiers')
        if i is not None and i.findtext('hetid')=='LIG' and i.findtext('chain')==chain and i.findtext('position')=='1': sites.append(s)
    if len(sites)!=1: raise ValueError('PLIP did not uniquely identify intended ligand (not a zero-contact result)')
    rows=[]; node=sites[0].find('interactions')
    if node is None: raise ValueError('Missing interactions section')
    for group in node:
        for x in group:
            if x.tag not in TYPES: raise ValueError(f'Unsupported PLIP contact: {x.tag}')
            fields={e.tag:e.text.strip() for e in x if len(e)==0 and e.text is not None}
            if not all(fields.get(k) for k in ['reschain','resnr','restype']): raise ValueError('Missing protein residue identity')
            direction=fields.get('protisdon',fields.get('protispos','')).lower()
            row=dict(type=x.tag,chain=fields['reschain'],residue=fields['resnr'],aa=fields['restype'],direction=direction,fields=fields)
            for name in ['ligcoo','protcoo']:
                v=x.find(name)
                if v is not None:
                    try:
                        xyz=[float(v.findtext(k)) for k in 'xyz']
                        if np.isfinite(xyz).all(): row[name]=xyz
                    except (ValueError,TypeError): pass
            rows.append(row)
    return rows

def fingerprint(rows): return {tuple(r[k] for k in ['chain','residue','aa','type','direction']) for r in rows}
def similarity(a,b): return len(a&b)/len(a|b) if a|b else None

def analyze(root, specs, approved, exe):
    if not approved or not specs or len(specs)>30: raise ValueError('Review and select 1–30 structures')
    out=Path(root)/uuid.uuid4().hex[:16]; out.mkdir(parents=True)
    report={'utc':datetime.now(timezone.utc).isoformat(),'status':'RUNNING','results':[],'plip':str(exe)}
    def save():
        p=out/'report.tmp'; p.write_text(json.dumps(report,indent=2,allow_nan=False)); p.replace(out/'report.json')
    save()
    for label,run,index in specs:
        run=Path(run); item={'label':label,'source_run':str(run),'pose':index,'status':'FAILED'}; dest=out/f'item_{len(report["results"])+1:03d}'; dest.mkdir(); item['folder']=dest.name
        try:
            m,ms=load_run(run); protein=run/'protein.pdb'; item['protein_sha256']=sha(protein)
            if index==0:
                verify(run/'reference.sdf',m['inputs']['reference.sdf']['sha256']); mol=Chem.SDMolSupplier(str(run/'reference.sdf'))[0]
                if mol is None or Chem.MolToInchiKey(mol)!=Chem.MolToInchiKey(ms[0]): raise ValueError('Reference identity mismatch')
            else:
                if not 1<=index<=len(ms): raise ValueError('Invalid pose')
                mol=ms[index-1]; item['score']=m['results'][index-1]['score']; item['rmsd_A']=m['results'][index-1].get('reference_rmsd_A')
            item['inchikey']=Chem.MolToInchiKey(mol); text,chain=complex_pdb(protein,mol); (dest/'complex.pdb').write_text(text); Chem.MolToMolFile(mol,str(dest/'ligand.sdf')); shutil.copyfile(protein,dest/'protein.pdb')
            cmd=[str(exe),'-f',str((dest/'complex.pdb').resolve()),'-x','-o',str(dest.resolve()),'--maxthreads','1']; item['command']=cmd
            with (dest/'plip.log').open('w') as log: subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=300)
            xmls=list(dest.glob('*.xml'))
            if len(xmls)!=1: raise ValueError('Expected one PLIP XML report')
            item['contacts']=parse_xml(xmls[0],chain); item['xml_sha256']=sha(xmls[0]); item['status']='OK'; item['ligand_chain']=chain
        except Exception as e: item['error']=str(e)
        report['results'].append(item); save()
    n=sum(r['status']=='OK' for r in report['results']); report['status']='COMPLETED' if n==len(specs) else 'PARTIAL' if n else 'FAILED'; save(); return out,report
