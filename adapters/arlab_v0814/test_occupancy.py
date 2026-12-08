import numpy as np
import mdtraj as md
from rdkit import Chem
from occupancy import mask,ligand_roles,sha

def test_geometry():
    t=md.Topology(); c=t.add_chain(); r=t.add_residue('LIG',c)
    for name,el in [('N',md.element.nitrogen),('H',md.element.hydrogen),('O',md.element.oxygen)]: t.add_atom(name,el,r)
    q=md.Trajectory(np.array([[[0,0,0],[.1,0,0],[.3,0,0]],[[0,0,0],[.1,0,0],[.5,0,0]],[[0,0,0],[.1,0,0],[.1,.2,0]]]),t,unitcell_lengths=np.ones((3,3))*2,unitcell_angles=np.ones((3,3))*90)
    assert mask(q,np.array([[0,1,2]])).ravel().tolist()==[True,False,False]
    assert mask(q,np.empty((0,3),int)).shape==(3,0)

def test_periodic():
    t=md.Topology(); c=t.add_chain(); r=t.add_residue('LIG',c)
    for el in [md.element.nitrogen,md.element.hydrogen,md.element.oxygen]: t.add_atom(el.symbol,el,r)
    q=md.Trajectory([[[1.8,0,0],[1.9,0,0],[.1,0,0]]],t,unitcell_lengths=[[2,2,2]],unitcell_angles=[[90,90,90]])
    assert mask(q,np.array([[0,1,2]]))[0,0]

def test_roles():
    m=Chem.AddHs(Chem.MolFromSmiles('CC(=O)NCC(=O)[O-]')); d,a=ligand_roles(m)
    assert 3 in d and 3 not in a and 7 in a

def test_hash(tmp_path):
    p=tmp_path/'x'; p.write_text('a'); h=sha(p); p.write_text('b'); assert sha(p)!=h

def test_pipeline(tmp_path):
    import json, pandas as pd
    from occupancy import analyze
    run=tmp_path/'run'; run.mkdir(); t=md.Topology(); c=t.add_chain('A'); r=t.add_residue('ALA',c,resSeq=1)
    a=t.add_atom('N',md.element.nitrogen,r); h=t.add_atom('H',md.element.hydrogen,r); t.add_bond(a,h)
    m=Chem.AddHs(Chem.MolFromSmiles('C=O')); c=t.add_chain('Z'); r=t.add_residue('LIG',c,resSeq=2)
    for i,a in enumerate(m.GetAtoms()): t.add_atom(f'{a.GetSymbol()}{i+1}',md.element.get_by_symbol(a.GetSymbol()),r)
    for b in m.GetBonds(): t.add_bond(t.atom(2+b.GetBeginAtomIdx()),t.atom(2+b.GetEndAtomIdx()))
    xyz=np.array([[[0,0,0],[.1,0,0],[.4,0,0],[.3,0,0],[.45,.1,0],[.45,-.1,0]],[[0,0,0],[.1,0,0],[.7,0,0],[.6,0,0],[.75,.1,0],[.75,-.1,0]]],dtype=np.float32)
    q=md.Trajectory(xyz,t,unitcell_lengths=np.ones((2,3))*2,unitcell_angles=np.ones((2,3))*90)
    q[0].save_pdb(str(run/'topology.pdb')); q.save_dcd(str(run/'trajectory.dcd')); Chem.MolToMolFile(m,str(run/'prepared_ligand.sdf'))
    meta={'status':'COMPLETE','protein_atoms':2,'ligand_indices':list(range(2,6)),'total_atoms':6,'config':{'steps':200,'interval':100,'timestep':2},'outputs':{p.name:sha(p) for p in run.iterdir()}}
    (run/'manifest.json').write_text(json.dumps(meta)); result=analyze(run,tmp_path/'results'); rep=json.loads((result/'report.json').read_text()); assert rep['any_hbond_pct']==50; assert rep['frames_analyzed']==2; assert pd.read_csv(result/'residues.csv').occupancy_pct.max()==50
