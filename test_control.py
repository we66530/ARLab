import json, time
import pytest
from lab import Lab,demo
from orchestrator import Control,child,resource
import bridge as b
from test_lab import fastclock,cfg

def setup(tmp):
    bio=tmp/'bio'; lab=Lab(bio/'v100'/'lab',bio/'v097',clock=fastclock()); c=Control(bio/'v100',bio,tmp/'md',lab); return c,lab

def wait(c):
    c.thread.join(10); assert not c.thread.is_alive()

def test_project_and_report(tmp_path):
    c,l=setup(tmp_path); p=c.create({'objective':'test','compound':'DEMO compound','reviewer':'test'}); assert c.get(p['id'])['status']=='READY'
    with pytest.raises(ValueError): c.start(p['id'],'report',{})
    with pytest.raises(ValueError): c.start(p['id'],'shell',{'approved':True})
    c.start(p['id'],'report',{'approved':True}); wait(c); r=c.get(p['id']); assert r['steps'][0]['status']=='COMPLETED'; assert b.sha(r['artifacts']['report']['path'])==r['artifacts']['report']['sha256']

def test_replay_pipeline(tmp_path):
    c,l=setup(tmp_path); s=demo(l.root); p=c.create({'objective':'test','compound':'DEMO compound','reviewer':'test'}); c.start(p['id'],'replay_pipeline',cfg(s)); wait(c); r=c.get(p['id']); assert r['steps'][0]['status']=='COMPLETED'; result=r['artifacts']['replay_pipeline']; assert b.sha(result['pipeline_report'])==result['pipeline_report_sha256']; assert l.view()['results'][0]['records'][0]['value']==2.1

def test_persistent_interrupted(tmp_path):
    c,l=setup(tmp_path); p=c.create({'objective':'test','compound':'X','reviewer':'test'}); p['status']='RUNNING'; p['steps']=[{'status':'RUNNING'}]; c.store(p); c.guard.close(); other=Control(c.root,c.bio,c.md,l); assert other.get(p['id'])['status']=='INTERRUPTED'; assert other.get(p['id'])['steps'][0]['status']=='INTERRUPTED'

def test_resource_and_path(tmp_path):
    with resource(tmp_path):
        with pytest.raises(ValueError):
            with resource(tmp_path): pass
    with pytest.raises(ValueError): child(tmp_path,'../outside')
    (tmp_path/'x').symlink_to('/tmp')
    with pytest.raises(ValueError): child(tmp_path,'x')

def test_literature_archive(tmp_path,monkeypatch):
    import evidence as e
    rows=[{'title':'test article','pmid':'123'}]; raw=json.dumps({'resultList':{'result':rows}}).encode(); monkeypatch.setattr(e,'search',lambda q,n:(rows,raw,'mock://source'))
    c,l=setup(tmp_path); p=c.create({'objective':'test','compound':'X','reviewer':'test'}); c.start(p['id'],'literature',{'approved':True}); wait(c); a=c.get(p['id'])['artifacts']['literature']; assert a['articles'][0]['title']=='test article'; assert b.sha(a['path']+'/response.json')==a['sha256']

def test_snapshot_mismatch(tmp_path):
    c,l=setup(tmp_path); s=demo(l.root); p=c.create({'objective':'test','compound':'Wrong compound','reviewer':'test'}); c.start(p['id'],'virtual_lab',cfg(s)); wait(c); assert c.get(p['id'])['status']=='FAILED'; assert l.view()['status']=='IDLE'

def test_old_snapshot(tmp_path):
    c,l=setup(tmp_path); l.legacy=tmp_path/'old'; p=demo(l.legacy); assert l.snapshot('v099legacy',p.name)==p

def test_no_double_server(tmp_path):
    c,l=setup(tmp_path)
    with pytest.raises(BlockingIOError): Control(c.root,c.bio,c.md,l)

def test_real_dynamic_subprocess(tmp_path):
    import sys
    from pathlib import Path
    adapter=Path(__file__).parent/'adapters'/'arlab_v0814'
    sys.path.insert(0,str(adapter))
    try:
        from test_dynamic import fixture
        c,l=setup(tmp_path); root=c.md/'complex_md_runs'; root.mkdir(parents=True); run=fixture(root)
        p=c.create({'objective':'test','compound':'X','reviewer':'test'}); c.start(p['id'],'guided_pipeline',{'approved':True,'run':run.name,'stride':1,'include_endpoint':False,'freeze_snapshot':False}); wait(c)
        r=c.get(p['id']); assert r['steps'][0]['status']=='COMPLETED',r
        assert r['artifacts']['guided_pipeline']['molecular']['dynamic']['metrics']['any_contact_pct']==50
        assert r['artifacts']['guided_pipeline']['molecular']['dynamic']['metrics']['any_hbond_pct']==50
        assert len(r['steps'][0]['substeps'])==1
        assert (Path(r['artifacts']['guided_pipeline']['molecular']['extended']['path'])/'chemical'/'report.json').exists()
    finally: sys.path.remove(str(adapter))

def test_gpu_check_refuses_loaded(tmp_path,monkeypatch):
    import evidence as e
    c,l=setup(tmp_path); monkeypatch.setattr(e,'get',lambda *a,**kw:b'{"models":[{"name":"x"}]}')
    with pytest.raises(ValueError,match='Unload'): c.gpu_check()

def test_docking_path_restriction(tmp_path):
    c,l=setup(tmp_path)
    assert c.docking_path('unified_runs/abc')==c.v07/'unified_runs'/'abc'
    with pytest.raises(ValueError): c.docking_path('unified_runs/../abc')
    with pytest.raises(ValueError): c.docking_path('/tmp/abc')
