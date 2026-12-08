import json
import pytest
import evidence as e
import bridge as b
from test_evidence import record, TEXT

def fixture(tmp):
    root=tmp/'bio'
    for split,val in [('development','1.4'),('holdout','9.7')]:
        text=TEXT.replace('1.4',val); rec=record(); rec['fields']['value']=val
        for x in rec['evidence']: x['quote']=text
        p=e.create_source(root,{'study_id':'S-'+split,'locator':'fixture'},text.encode(),'text',True)
        e.review(p,[rec],'tester',True,split,root/'reviews'/split,True,True)
    return b.snapshot(root,'DEMO compound','synthetic_demo',tmp/'snap')

def decision(model,candidates,ev,objective,out,history):
    assert '9.7' not in json.dumps([candidates,ev,history]); assert not history
    return dict(candidate_id=candidates[0]['id'],hypothesis='Test',rationale='Reviewed evidence',evidence_ids=['B0001'],prediction=2.,limitations='Synthetic only')

def test_holdout(tmp_path):
    p=fixture(tmp_path); cat=b.catalog(p,'holdout'); assert '9.7' not in json.dumps(cat)
    r=b.loop(p,'holdout',[cat[0]['id']],1,'test','fake','reviewer',True,tmp_path/'loop',decider=decision)
    assert r['results'][0]['records'][0]['value']==9.7
    assert (tmp_path/'loop/round_01/frozen_query.json').exists()
    assert r['results'][0]['absolute_errors']==[7.699999999999999]

def test_adaptive_holdout_rejected(tmp_path):
    p=fixture(tmp_path)
    with pytest.raises(ValueError): b.loop(p,'holdout',[b.catalog(p,'holdout')[0]['id']],1,'test','fake','r',True,tmp_path/'loop',True,decision)

def test_invalid_decision():
    d=dict(candidate_id='BAD',hypothesis='x',rationale='x',evidence_ids=[],prediction=None,limitations='x')
    with pytest.raises(ValueError): b.validate_decision(d,['Q'],set())
    d['candidate_id']='Q'; d['evidence_ids']=['fake']
    with pytest.raises(ValueError): b.validate_decision(d,['Q'],set())

def test_snapshot_tamper(tmp_path):
    p=fixture(tmp_path); (p/'replay.csv').write_text('changed')
    with pytest.raises(ValueError): b.load_snapshot(p)

def test_synthetic_isolation(tmp_path):
    with pytest.raises(ValueError): b.snapshot(tmp_path,'x','synthetic_demo',tmp_path/'s',{'compound':'x'})

def test_molecular(tmp_path):
    p=tmp_path/'md'; p.mkdir(); names=['source.pdb','prepared_ligand.sdf','trajectory.dcd','topology.pdb']
    for k in names: (p/k).write_text(k)
    m={'status':'COMPLETE','outputs':{k:b.sha(p/k) for k in names},'ligand_indices':[1],'ligand_identity':{'prepared_inchikey':'test'},'config':{'steps':5000,'timestep':2}}
    e.save(p/'manifest.json',m); x=b.molecular(p,'KGN','FLNA','R',True); assert x['items'][0]['production_segment_ps']==10
    (p/'trajectory.dcd').write_text('changed')
    with pytest.raises(ValueError): b.molecular(p,'KGN','FLNA','R',True)

def test_demo(tmp_path):
    src=tmp_path/'src'; records=json.loads(__import__('pathlib').Path(__file__).with_name('demo_records.json').read_text()); assert len(records)==2
    for split,i in [('development',0),('holdout',1)]:
        p=e.create_source(src,{'study_id':'D-'+split,'locator':'fixture'},__import__('pathlib').Path(__file__).with_name('demo.txt').read_bytes(),'text',True)
        e.review(p,[records[i]],'r',True,split,src/'reviews'/split,True,True)
    s=b.snapshot(src,'DEMO compound','synthetic_demo',tmp_path/'snap'); assert b.reveal(s,b.catalog(s,'holdout')[0],'holdout')['records'][0]['value']==2.1
