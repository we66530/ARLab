import json, shutil
import numpy as np
import pandas as pd
import pytest
import mdtraj as md
from base_md import sha
from chemistry import image,ring_kind,cation_pi,extended
from energetics import unwrap
from production import protocol,concatenate,lineage
from loop import budget,decision
from test_dynamic import fixture
from workflow import REQUIRED

def test_periodic_image():
    np.testing.assert_allclose(image(np.array([1.9,0,0]),np.eye(3)*2),[-.1,0,0])

def test_ring_geometry():
    box=np.eye(3)*3; a=(np.zeros(3),np.array([0,0,1])); b=(np.array([0,0,.4]),np.array([0,0,1]))
    assert ring_kind(a,b,box)=='pi_parallel'; assert cation_pi(b[0],a,box)
    assert ring_kind(a,(np.array([0,0,.4]),np.array([1,0,0])),box)=='pi_tshape'
    assert not cation_pi(np.array([.4,0,0]),a,box)

def test_extended(tmp_path):
    p=extended(fixture(tmp_path),tmp_path/'out')/'chemical'; a=np.load(p/'fingerprint.npz')['bits']; assert a.shape==(2,8); assert a[:,0].tolist()==[True,False]; assert not a[:,3:].any(); assert len(pd.read_csv(p/'features.csv'))==8

def test_unwrap():
    t=md.Topology(); c=t.add_chain(); r=t.add_residue('ALA',c); a=t.add_atom('C',md.element.carbon,r); b=t.add_atom('N',md.element.nitrogen,r); t.add_bond(a,b); r=t.add_residue('LIG',t.add_chain()); a=t.add_atom('C',md.element.carbon,r); b=t.add_atom('O',md.element.oxygen,r); t.add_bond(a,b)
    x=np.array([[1.95,0,0],[.05,0,0],[.2,0,0],[.3,0,0]]); y=unwrap(x,np.eye(3)*2,t,2); assert np.allclose(np.diff(y[:,0]),[.1,.15,.1])

def make_chain(tmp):
    p=fixture(tmp); m=json.loads((p/'manifest.json').read_text()); m['config'].update(seed=42,platform='CPU');
    for k in REQUIRED:
        if not (p/k).exists(): (p/k).write_text(k)
    m['outputs']={k:sha(p/k) for k in REQUIRED}; (p/'manifest.json').write_text(json.dumps(m)); q=p.parent/'child'; shutil.copytree(p,q); m.update(parent_run=str(p),parent_manifest_sha256=sha(p/'manifest.json'),start_step=200,end_step=400); (q/'manifest.json').write_text(json.dumps(m)); return p,q

def test_concat(tmp_path):
    p,q=make_chain(tmp_path); dest=concatenate(q,tmp_path/'out'); t=md.load(str(dest/'trajectory.dcd'),top=str(dest/'topology.pdb')); original=md.load(str(p/'trajectory.dcd'),top=str(p/'topology.pdb')); assert t.n_frames==4; np.testing.assert_allclose(t.xyz[:2],original.xyz,atol=1e-6); np.testing.assert_allclose(t.unitcell_lengths[:2],original.unitcell_lengths,atol=1e-6); assert json.loads((dest/'manifest.json').read_text())['config']['steps']==400

def test_lineage_invalid(tmp_path):
    p,q=make_chain(tmp_path); m=json.loads((q/'manifest.json').read_text()); m['start_step']=100; (q/'manifest.json').write_text(json.dumps(m));
    with pytest.raises(ValueError,match='discontinuity'):lineage(q)

def test_protocol():
    p=protocol({'production_protocol':True,'timestep':2}); assert p['npt_steps_each']==50000 and p['restraints_kcal_mol_A2'][-1]==0
    assert protocol({}) is None

def test_budget():
    assert budget(2,50,100)==10000
    with pytest.raises(ValueError):budget(6,50,100)
    with pytest.raises(ValueError):budget(1,10001,100)

def test_salt_groups():
    from chemistry import groups
    from rdkit import Chem
    t=md.Topology(); c=t.add_chain('A'); r=t.add_residue('ASP',c); t.add_atom('OD1',md.element.oxygen,r); t.add_atom('OD2',md.element.oxygen,r)
    mol=Chem.AddHs(Chem.MolFromSmiles('C[NH3+]')); r=t.add_residue('LIG',t.add_chain('Z'))
    for i,a in enumerate(mol.GetAtoms()): t.add_atom(f'{a.GetSymbol()}{i+1}',md.element.get_by_symbol(a.GetSymbol()),r)
    rr,g,lp,ln,lc,lr=groups(t,2,mol); assert g[0][1]==[0,1] and lp==[3] and not ln

def test_decision_reject_outside_scope(tmp_path,monkeypatch):
    import loop
    class Reply:
        def __enter__(self): return self
        def __exit__(self,*a): pass
        def read(self): return json.dumps({'message':{'content':json.dumps({'action':'REPLICATE_MD','rationale':'x','evidence_ids':['E01']})}})
    monkeypatch.setattr(loop.urllib.request,'urlopen',lambda *a,**k:Reply())
    with pytest.raises(ValueError,match='scope'): decision({'E01':1},'test',tmp_path/'decision',['EXTEND_MD','REQUIRE_HUMAN_REVIEW'])
