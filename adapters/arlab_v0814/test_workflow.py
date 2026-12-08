import pytest,json
from workflow import segment_bounds,validate_decision,read_run,comparison_key,REQUIRED,extend,replicate
from base_md import sha

def test_bounds():
    assert segment_bounds({'config':{'steps':5000,'interval':100}},5000)==(5000,10000)
    assert segment_bounds({'config':{'steps':5000,'interval':100},'end_step':10000},5000)==(10000,15000)
@pytest.mark.parametrize('steps',[0,101,5000001,1000100])
def test_invalid_bounds(steps):
    with pytest.raises(ValueError): segment_bounds({'config':{'steps':5000,'interval':100}},steps)
def test_decision():
    d={'action':'EXTEND_MD','rationale':'short run','evidence_ids':['E01']}; assert validate_decision(d,['E01'])==d
    for change in ({'action':'shell'},{'evidence_ids':['fake']}):
        with pytest.raises(ValueError): validate_decision(dict(d,**change),['E01'])
def test_hash(tmp_path):
    for k in REQUIRED: (tmp_path/k).write_text(k)
    m={'status':'COMPLETE','ligand_indices':[1],'outputs':{k:sha(tmp_path/k) for k in REQUIRED}}
    (tmp_path/'manifest.json').write_text(json.dumps(m)); assert read_run(tmp_path)==m
    (tmp_path/'checkpoint.chk').write_text('changed')
    with pytest.raises(ValueError): read_run(tmp_path)
def test_review(tmp_path):
    for f in (extend,replicate):
        with pytest.raises(ValueError,match='review'): f(tmp_path,tmp_path,42)
def test_comparison_key():
    m={'config':{'seed':1,'steps':5000},'outputs':{'source.pdb':'a','source_ligand.sdf':'b'},'ligand_identity':{},'forcefields':[],'versions':{}}
    a=comparison_key(m); m['config']['seed']=2; assert comparison_key(m)==a
    m['config']['steps']=10000; assert comparison_key(m)!=a
