import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'adapters'/'arlab_v079'))
from engine import checked,dock,digest
p=Path(sys.argv[1]); c=json.loads(p.read_text()); rec=Path(c['receptor']); lig=Path(c['ligand'])
for name,h in c['hashes'].items():
    if digest(name)!=h: raise ValueError('Prepared input changed')
r,_=checked(rec,'receptor'); l,_=checked(lig,'ligand')
out,m=dock(c['root'],r,l,c['center'],c['size'],c['rationale'],approved=True,protein=rec/'cleaned.pdb',seed=42,exhaustiveness=32,cpu=8)
if m['status']!='DOCKING_COMPLETED': raise ValueError(str(out)+': '+str(m.get('error')))
(p.parent/'worker_result.json').write_text(json.dumps({'id':'unified_runs/'+out.name,'path':str(out),'sha256':digest(out/'manifest.json'),'poses':m['results'],'status':'DOCKING_COMPLETED'}))
