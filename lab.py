"""Bounded, virtual-only research scheduler. No hardware adapters or generated assay values."""
import threading, time, json, os, re
from pathlib import Path
import evidence as e
import bridge as b

DEVICES={'transport':3,'liquid':4,'inc':8,'qpcr':8,'reader':8,'lc':8}
ROUTES={'qpcr':'qpcr','reader':'reader','lc':'lc','generic':None}

def schedule(rounds,station):
    if type(rounds)!=int or not 1<=rounds<=5 or station not in ROUTES: raise ValueError('Invalid schedule budget/station')
    tasks=[]; t=0
    for i in range(1,rounds+1):
        route=['transport','liquid','inc','transport']+([station] if ROUTES[station] else [])
        for dev in route:
            tasks.append({'id':len(tasks)+1,'round':i,'device':dev,'start':t,'end':t+DEVICES[dev],'duration':DEVICES[dev],'depends_on':[len(tasks)] if tasks else []}); t+=DEVICES[dev]
    return tasks

def demo(root):
    p=root/'demo_sources'/e.uid(); p.mkdir(parents=True)
    records=b.read(Path(__file__).with_name('demo_records.json'))
    for split,i in [('development',0),('holdout',1)]:
        src=e.create_source(p,{'study_id':'DEMO-99-'+split,'locator':'bundled-demo','title':'Synthetic software test'},Path(__file__).with_name('demo.txt').read_bytes(),'text',True)
        e.review(src,[records[i]],'synthetic fixture',True,split,p/'reviews'/e.uid(),True,True)
    return b.snapshot(p,'DEMO compound','synthetic_demo',root/'snapshots'/e.uid())

class Lab:
    def __init__(self,root,previous,decider=b.ask,clock=time.monotonic):
        self.root=Path(root); self.previous=Path(previous); self.legacy=None; self.decider=decider; self.clock=clock
        self.lock=threading.RLock(); self.stop=threading.Event(); self.thread=None; self.out=None
        self.state={'status':'IDLE','events':[],'schedule':[],'results':[],'device':None,'progress':0}
    def snapshots(self):
        return [{'id':p.parent.name,'origin':origin,'compound':b.read(p).get('compound'),'kind':b.read(p).get('data_kind')} for origin,root in ([('v097',self.previous),('v099',self.root)]+([('v099legacy',self.legacy)] if self.legacy else [])) for p in sorted((root/'snapshots').glob('*/manifest.json'))]
    def snapshot(self,origin,ident):
        if origin not in ('v097','v099','v099legacy') or (origin=='v099legacy' and not self.legacy) or not re.fullmatch(r'[A-Za-z0-9_-]{1,100}',ident): raise ValueError('Invalid snapshot ID')
        base=({'v097':self.previous,'v099':self.root,'v099legacy':self.legacy}[origin])/'snapshots'; p=base/ident
        if p.resolve().parent!=base.resolve(): raise ValueError('Snapshot path outside archive')
        b.load_snapshot(p); return p
    def view(self):
        with self.lock: return json.loads(json.dumps(self.state,allow_nan=False))
    def emit(self,kind,**kwargs):
        with self.lock:
            event={'seq':len(self.state['events'])+1,'time':e.now(),'type':kind,**kwargs}; self.state['events'].append(event)
            with (self.out/'events.jsonl').open('a') as f: f.write(json.dumps(event,ensure_ascii=False,allow_nan=False)+'\n'); f.flush(); os.fsync(f.fileno())
    def start(self,cfg):
        with self.lock:
            if self.thread and self.thread.is_alive(): raise ValueError('Run already active')
            if cfg.get('approved') is not True or not isinstance(cfg.get('reviewer'),str) or not cfg['reviewer'].strip(): raise ValueError('Explicit simulation approval and reviewer required')
            p=self.snapshot(cfg['origin'],cfg['snapshot']); m,_,_=b.load_snapshot(p); mh=b.sha(p/'manifest.json')
            split=cfg['split']; cat=b.catalog(p,split); ids=cfg['ids']; rounds=cfg['rounds']; station=cfg['station']; speed=cfg['speed']
            if not isinstance(ids,list) or not 1<=len(ids)<=100 or len(set(ids))!=len(ids) or not set(ids)<= {x['id'] for x in cat}: raise ValueError('Invalid approved queries')
            if type(rounds)!=int or not 1<=rounds<=min(5,len(ids)): raise ValueError('Invalid rounds')
            if type(speed) not in (int,float) or speed not in (.5,1,2,4): raise ValueError('Invalid playback speed')
            if cfg.get('mode') not in ('manual','ai') or (split=='holdout' and cfg.get('adaptive')): raise ValueError('Invalid mode/adaptive holdout')
            if not isinstance(cfg.get('objective'),str) or not cfg['objective'].strip() or len(cfg['objective'])>2000: raise ValueError('Objective required')
            if cfg['mode']=='ai' and (not isinstance(cfg.get('model'),str) or not cfg['model'].strip()): raise ValueError('Model required')
            tasks=schedule(rounds,station); ev=b.public_evidence(p); remaining=[next(x for x in cat if x['id']==i) for i in ids]
            self.out=self.root/'runs'/e.uid(); self.out.mkdir(parents=True); self.stop.clear()
            e.save(self.out/'plan.json',{'config':cfg,'snapshot':str(p),'snapshot_sha256':mh,'schedule':tasks,'scope':'virtual animation only; not a laboratory protocol'})
            self.state={'status':'RUNNING','run_id':self.out.name,'events':[],'schedule':tasks,'results':[],'device':None,'progress':0,'round':0,'stage':'starting','compound':m['compound'],'kind':m['data_kind'],'split':split,'objective':cfg['objective'],'decision':None,'completed_tasks':[],'task_id':None}
            self.emit('RUN_STARTED'); self.thread=threading.Thread(target=self.execute,args=(p,mh,cfg,ev,remaining,tasks),daemon=True); self.thread.start(); return self.out.name
    def check(self,p,mh):
        if self.stop.is_set(): raise InterruptedError('Cancelled')
        if b.sha(p/'manifest.json')!=mh: raise ValueError('Snapshot manifest changed')
        b.load_snapshot(p)
    def execute(self,p,mh,cfg,ev,remaining,tasks):
        status='COMPLETED'; error=None; results=[]
        try:
            for i in range(1,cfg['rounds']+1):
                self.check(p,mh); rd=self.out/f'round_{i:02d}'; rd.mkdir()
                with self.lock: self.state.update(round=i,stage='design',device=None,progress=0,decision=None,task_id=None)
                self.emit('DESIGN_STARTED',round=i)
                if cfg['mode']=='ai':
                    d=self.decider(cfg['model'],remaining,ev,cfg['objective'],rd,results if cfg.get('adaptive') else [])
                else:
                    d={'candidate_id':remaining[0]['id'],'hypothesis':'Manual approved historical query','rationale':'Manual sequence; no AI inference','evidence_ids':[],'prediction':None,'limitations':'Virtual equipment only'}
                b.validate_decision(d,[x['id'] for x in remaining],{x['id'] for x in ev}); e.save(rd/'decision.json',d); self.check(p,mh)
                with self.lock: self.state['decision']=d
                if d['candidate_id']=='STOP': status='STOPPED'; break
                c=next(x for x in remaining if x['id']==d['candidate_id']); e.save(rd/'frozen_query.json',c); self.emit('QUERY_FROZEN',round=i,candidate_id=c['id'])
                for task in [x for x in tasks if x['round']==i]:
                    self.check(p,mh)
                    with self.lock:
                        if not set(task['depends_on'])<=set(self.state['completed_tasks']): raise ValueError('Task dependency incomplete')
                        self.state.update(stage='device_run',device=task['device'],task_id=task['id'],progress=0)
                    self.emit('DEVICE_STARTED',round=i,device=task['device'],task_id=task['id']); start=self.clock()
                    while True:
                        if self.stop.wait(.05): raise InterruptedError('Cancelled')
                        f=min(1,(self.clock()-start)*cfg['speed']/task['duration'])
                        with self.lock: self.state['progress']=f
                        if f>=1: break
                    with self.lock: self.state['completed_tasks'].append(task['id'])
                    self.emit('DEVICE_COMPLETED',round=i,device=task['device'],task_id=task['id'],provenance='VIRTUAL_ANIMATION_ONLY')
                self.check(p,mh)
                r=b.reveal(p,c,cfg['split']); pred=d['prediction']; r['prediction']=pred; r['absolute_errors']=[abs(x['value']-pred) for x in r['records']] if pred is not None else []
                with self.lock:
                    if self.stop.is_set(): raise InterruptedError('Cancelled')
                    e.save(rd/'replay.json',r); results.append(r); self.state.update(results=results.copy(),stage='replay',device=None,progress=1,task_id=None)
                    self.emit('HISTORICAL_RESULT_REVEALED',round=i,data_kind=r['data_kind'],records=len(r['records']))
                remaining.remove(c)
        except InterruptedError: status='CANCELLED'
        except Exception as ex: status='FAILED'; error=str(ex)
        finally:
            with self.lock:
                self.state.update(status=status,error=error,stage='finished',device=None,task_id=None)
                self.emit('RUN_FINISHED',status=status,error=error)
                e.save(self.out/'report.json',self.state)
    def cancel(self):
        with self.lock:
            if self.thread and self.thread.is_alive(): self.stop.set()
