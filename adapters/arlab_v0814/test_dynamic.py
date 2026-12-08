import json
import numpy as np
import pandas as pd
import mdtraj as md
from rdkit import Chem
from dynamic import analyze,read_result,jaccard,sha
from evaluation import validate,evidence
import pytest

def fixture(tmp):
    run=tmp/'run';run.mkdir();t=md.Topology();c=t.add_chain('A');r=t.add_residue('ALA',c,resSeq=1);a=t.add_atom('N',md.element.nitrogen,r);h=t.add_atom('H',md.element.hydrogen,r);t.add_bond(a,h)
    m=Chem.AddHs(Chem.MolFromSmiles('C=O'));c=t.add_chain('Z');r=t.add_residue('LIG',c,resSeq=2)
    for i,a in enumerate(m.GetAtoms()):t.add_atom(f'{a.GetSymbol()}{i+1}',md.element.get_by_symbol(a.GetSymbol()),r)
    for b in m.GetBonds():t.add_bond(t.atom(2+b.GetBeginAtomIdx()),t.atom(2+b.GetEndAtomIdx()))
    xyz=np.array([[[0,0,0],[.1,0,0],[.4,0,0],[.3,0,0],[.45,.1,0],[.45,-.1,0]],[[0,0,0],[.1,0,0],[.7,0,0],[.6,0,0],[.75,.1,0],[.75,-.1,0]]],dtype=np.float32)
    q=md.Trajectory(xyz,t,unitcell_lengths=np.ones((2,3))*2,unitcell_angles=np.ones((2,3))*90);q[0].save_pdb(str(run/'topology.pdb'));q.save_dcd(str(run/'trajectory.dcd'));Chem.MolToMolFile(m,str(run/'prepared_ligand.sdf'))
    meta={'status':'COMPLETE','protein_atoms':2,'ligand_indices':list(range(2,6)),'total_atoms':6,'config':{'steps':200,'interval':100,'timestep':2},'outputs':{p.name:sha(p) for p in run.iterdir()}}
    (run/'manifest.json').write_text(json.dumps(meta));return run

def test_analysis(tmp_path):
    p=analyze(fixture(tmp_path),tmp_path/'out');r,res,frames,bits=read_result(p);assert r['any_contact_pct']==50 and r['any_hbond_pct']==50;assert res.contact_pct.iloc[0]==50;assert bits.tolist()==[[True,True,False],[False,False,False]];assert frames.time_ps.tolist()==[.2,.4];assert evidence(p)['E01']['frames']==2

def test_stride(tmp_path):
    p=analyze(fixture(tmp_path),tmp_path/'out',discard=1);r,res,frames,bits=read_result(p);assert r['any_contact_pct']==0 and len(bits)==1

def test_source_hash(tmp_path):
    run=fixture(tmp_path);(run/'prepared_ligand.sdf').write_text('bad');
    with pytest.raises(ValueError,match='hash'):analyze(run,tmp_path/'out')

def test_jaccard():
    a=jaccard([[1,1],[1,0],[0,0]]);assert a[0,1]==.5 and a[0,2]==0 and np.isnan(a[2,2])

def test_evidence_validation():
    r={'findings':[{'statement':'x','evidence_ids':['E01']}],'limitations':['x'],'next_steps':['x']};assert validate(r,{'E01':1})==r
    with pytest.raises(ValueError):validate(r,{'E02':1})
