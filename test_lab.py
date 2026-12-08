import json, time
import pytest
from lab import Lab, demo, schedule
import bridge as b

def cfg(p,mode='manual'):
    return dict(origin='v099',snapshot=p.name,split='holdout',ids=[b.catalog(p,'holdout')[0]['id']],rounds=1,station='qpcr',speed=4,mode=mode,adaptive=False,objective='Test',reviewer='tester',approved=True,model='fake')

def finish(l):
    l.thread.join(5); assert not l.thread.is_alive(); return l.view()

def fastclock():
    x=[0]
    def f(): x[0]+=100; return x[0]
    return f

def test_schedule():
    s=schedule(2,'qpcr'); assert len(s)==10
    assert all(x['start']==y['end'] and x['depends_on']==[y['id']] for y,x in zip(s,s[1:]))
    assert 'qpcr' not in [x['device'] for x in schedule(1,'generic')]

def test_replay_after_devices(tmp_path):
    p=demo(tmp_path); l=Lab(tmp_path,tmp_path/'prev',clock=fastclock()); l.start(cfg(p)); s=finish(l)
    assert s['status']=='COMPLETED'; assert s['results'][0]['records'][0]['value']==2.1
    types=[x['type'] for x in s['events']]; assert types.index('HISTORICAL_RESULT_REVEALED')>max(i for i,x in enumerate(types) if x=='DEVICE_COMPLETED')
    assert len(s['completed_tasks'])==5; assert (l.out/'report.json').exists()

def test_ai_holdout(tmp_path):
    p=demo(tmp_path)
    def decide(model,candidates,ev,objective,out,history):
        assert '2.1' not in json.dumps([candidates,ev,history]); assert not history
        return dict(candidate_id=candidates[0]['id'],hypothesis='Test',rationale='Test',evidence_ids=[],prediction=2,limitations='Synthetic')
    l=Lab(tmp_path,tmp_path/'prev',decider=decide,clock=fastclock()); l.start(cfg(p,'ai')); s=finish(l); assert s['status']=='COMPLETED'; assert s['results'][0]['absolute_errors']==pytest.approx([.1])

def test_cancel(tmp_path):
    p=demo(tmp_path); l=Lab(tmp_path,tmp_path/'prev'); l.start(cfg(p)); l.cancel(); s=finish(l); assert s['status']=='CANCELLED'; assert not s['results']

def test_approval(tmp_path):
    p=demo(tmp_path); l=Lab(tmp_path,tmp_path/'prev'); c=cfg(p); c['approved']=False
    with pytest.raises(ValueError): l.start(c)
    c['approved']=True;c['adaptive']=True
    with pytest.raises(ValueError): l.start(c)

def test_stop(tmp_path):
    p=demo(tmp_path); l=Lab(tmp_path,tmp_path/'prev',decider=lambda *a:dict(candidate_id='STOP',hypothesis='Stop',rationale='Stop',evidence_ids=[],prediction=None,limitations='Stop')); l.start(cfg(p,'ai')); s=finish(l); assert s['status']=='STOPPED'; assert not s['results']; assert not s['completed_tasks']

def test_tamper(tmp_path):
    p=demo(tmp_path); l=Lab(tmp_path,tmp_path/'prev'); (p/'replay.csv').write_text('bad')
    with pytest.raises(ValueError): l.start(cfg(p))
