import json
import pytest
import agent

def test_choice_valid():
    agent.validate_choice({'ids':['C001'],'evidence_ids':['PMID:1'],'rationale':'uncertain'},['C001'],['PMID:1'],1)
@pytest.mark.parametrize('ids,eids', [(['unknown'],[]),(['C001','C001'],[]),(['C001'],['invented'])])
def test_choice_rejects(ids,eids):
    with pytest.raises(ValueError): agent.validate_choice({'ids':ids,'evidence_ids':eids,'rationale':'x'},['C001'],['PMID:1'],2)
def test_hash(tmp_path):
    p=tmp_path/'x'; p.write_text('a'); h=agent.record_files(p); p.write_text('b')
    with pytest.raises(ValueError): agent.verify_files(h)
def test_stage_and_audit(tmp_path):
    f,s=agent.new(tmp_path,'test','model'); agent.event(f,s,'test',{'ok':True}); assert json.loads((f/'state.json').read_text())['events'][0]['output']['ok']
    with pytest.raises(ValueError): agent.execute(tmp_path,f,s,['C001'],20,'review',True,'plip')
def test_review_gate(tmp_path):
    f,s=agent.new(tmp_path,'test','model'); s['stage']='POCKETS'
    with pytest.raises(ValueError): agent.execute(tmp_path,f,s,['C001'],20,'review',False,'plip')
