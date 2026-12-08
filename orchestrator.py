"""Durable local research orchestration. All hardware routes are virtual-only."""
import os, json, re, sqlite3, threading, time, subprocess, sys, fcntl, contextlib
from pathlib import Path
import evidence as e
import bridge as b

TOOLS={
 'literature':('Europe PMC search and archive','CPU/network'),
 'acquire':('Archive selected search article','CPU/network'),
 'extract':('Propose source-grounded biological records','AI'),
 'review':('Human-approved source evidence review','CPU'),
 'dock':('Vina docking of reviewed prepared inputs','CPU'),
 'fresh_md':('Build complex MD from approved docking pose','GPU'),
 'production':('New staged production MD from reviewed run','GPU'),
 'concatenate':('Verify and concatenate checkpoint lineage','CPU'),
 'benchmark':('Retrospective 1IEP reference benchmark','CPU/optional AI'),
 'molecular_pipeline':('Analyze contacts, chemical fingerprint and optional endpoint score','CPU'),
 'guided_pipeline':('Analyze reviewed MD and optionally freeze cross-scale snapshot','CPU'),
 'dynamic':('Analyze completed MD trajectory','CPU'),
 'extended':('Extended chemical fingerprint','CPU'),
 'endpoint':('OBC2/ACE endpoint energy (not affinity)','CPU'),
 'extend':('Approved checkpoint continuation','GPU'),
 'replicate':('Independent MD replicate from reviewed inputs','GPU'),
 'compare':('Compare independent matched MD replicates','CPU'),
 'autonomous_md':('Bounded AI MD research loop','AI/GPU'),
 'snapshot':('Freeze reviewed molecular and biological evidence','CPU'),
 'virtual_lab':('Approved historical replay with virtual devices','AI/CPU'),
 'report':('Build provenance report','CPU'),
 'replay_pipeline':('Run approved virtual research and automatically archive final report','AI/CPU')}
LEGACY={'Literature / biological extraction':8523,'Target / pocket / docking agent':8515,'Complex MD preparation':8517,'Alternative pose / docking benchmark':8522,'Production protocol / MD loop':8521,'Replicate comparison':8520,'Cross-scale evidence review':8524}

def ident(s):
    if not isinstance(s,str) or not re.fullmatch(r'[A-Za-z0-9_-]{1,100}',s): raise ValueError('Invalid identifier')
    return s

def child(root,s):
    p=Path(root)/ident(s)
    if p.resolve().parent!=Path(root).resolve(): raise ValueError('Path outside archive')
    return p

def atomic(p,obj):
    p=Path(p); t=p.with_suffix('.tmp'); t.write_bytes(e.canonical(obj)); os.replace(t,p)

@contextlib.contextmanager
def resource(root):
    root.mkdir(parents=True,exist_ok=True)
    with (root/'compute.lock').open('a') as f:
        try: fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError: raise ValueError('ARLab v1 compute resource busy')
        yield f.fileno()

class Control:
    def __init__(self,root,bio,md,lab):
        self.root=Path(root); self.bio=Path(bio); self.md=Path(md); self.v07=Path(os.getenv('ARLAB_V07_ROOT',str(self.md.parent/'arlab_v07'))); self.lab=lab; self.root.mkdir(parents=True,exist_ok=True)
        self.guard=(self.root/'server.lock').open('a'); fcntl.flock(self.guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        self.lock=threading.RLock(); self.thread=None; self.cancelled=threading.Event(); self.db=self.root/'research.sqlite3'
        with self.conn() as c:
            c.execute('CREATE TABLE IF NOT EXISTS projects(id TEXT PRIMARY KEY, data TEXT NOT NULL)')
            for id_,raw in c.execute('SELECT id,data FROM projects').fetchall():
                s=json.loads(raw)
                if s['status']=='RUNNING':
                    s['status']='INTERRUPTED';
                    if s['steps'] and s['steps'][-1]['status']=='RUNNING': s['steps'][-1]['status']='INTERRUPTED'
                    s['error']='Server restarted; inspect partial outputs. No automatic resubmission.'; self.store(s,c)
    @contextlib.contextmanager
    def conn(self):
        c=sqlite3.connect(self.db,timeout=15)
        try:
            with c: yield c
        finally: c.close()
    def store(self,s,c=None):
        s['updated']=e.now(); raw=e.canonical(s).decode()
        if c is not None: c.execute('INSERT OR REPLACE INTO projects VALUES (?,?)',(s['id'],raw))
        else:
            with self.conn() as d: d.execute('INSERT OR REPLACE INTO projects VALUES (?,?)',(s['id'],raw))
    def get(self,id_):
        with self.conn() as c: row=c.execute('SELECT data FROM projects WHERE id=?',(ident(id_),)).fetchone()
        if not row: raise ValueError('Unknown project')
        return json.loads(row[0])
    def projects(self):
        with self.conn() as c: return [json.loads(r[0]) for r in c.execute('SELECT data FROM projects ORDER BY rowid DESC')]
    def create(self,cfg):
        fields={k:cfg.get(k,'').strip() if isinstance(cfg.get(k,''),str) else '' for k in ('objective','compound','reviewer')}
        if not all(fields.values()) or any(len(v)>2000 for v in fields.values()): raise ValueError('Objective, compound and reviewer required')
        s=dict(id=e.uid(),status='READY',created=e.now(),**fields,steps=[],artifacts={},error=None); (self.root/s['id']).mkdir(); self.store(s); return s
    def inventory(self):
        runs=[]
        for p in sorted((self.md/'complex_md_runs').glob('*/manifest.json')):
            try:
                m=b.read(p)
                if m.get('status')=='COMPLETE': runs.append({'id':p.parent.name,'ligand':m.get('ligand_identity'),'config':m.get('config')})
            except (ValueError,OSError): pass
        dock=[]
        for prefix in ('unified_runs','multi_pocket_docking'):
            base=self.v07/prefix
            for p in sorted(base.glob('**/manifest.json')):
                try:
                    if not p.resolve().is_relative_to(base.resolve()): continue
                    m=b.read(p)
                    if m.get('status')=='DOCKING_COMPLETED' and (p.parent/'protein.pdb').is_file(): dock.append({'id':str(p.parent.relative_to(self.v07)),'poses':m.get('results',[])})
                except (ValueError,OSError): pass
        return {'tools':TOOLS,'legacy':LEGACY,'md_runs':runs,'docking_runs':dock,'prepared_receptors':self.prepared('receptor'),'prepared_ligands':self.prepared('ligand'),'snapshots':self.lab.snapshots()}
    def prepared(self,kind):
        out=[]
        for p in sorted((self.v07/(kind+'_preparation')).glob('*/manifest.json')):
            try:
                m=b.read(p)
                if m.get('status')=='PREPARED_REVIEW_REQUIRED': out.append({'id':p.parent.name,'source':m.get('source'),'chains':m.get('chains'),'smiles':m.get('smiles')})
            except (ValueError,OSError): pass
        return out
    def docking_path(self,rel):
        if not isinstance(rel,str): raise ValueError('Invalid docking path')
        parts=rel.split('/')
        if len(parts)<2 or parts[0] not in ('unified_runs','multi_pocket_docking') or len(parts)>5: raise ValueError('Invalid docking path')
        p=self.v07
        for k in parts: p=child(p,k)
        if not p.resolve().is_relative_to(self.v07.resolve()): raise ValueError('Invalid docking path')
        return p
    def start(self,id_,tool,cfg):
        with self.lock:
            if tool not in TOOLS: raise ValueError('Unknown registered tool')
            if self.thread and self.thread.is_alive(): raise ValueError('Research tool busy')
            if self.lab.thread and self.lab.thread.is_alive(): raise ValueError('Virtual lab busy')
            s=self.get(id_)
            if cfg.get('approved') is not True: raise ValueError('Explicit approval required for each tool')
            self.cancelled.clear(); out=self.root/s['id']/e.uid(); out.mkdir(); s['status']='RUNNING'; s['error']=None
            step={'tool':tool,'id':out.name,'status':'RUNNING','started':e.now(),'config':cfg}; s['steps'].append(step); self.store(s)
            self.thread=threading.Thread(target=self.execute,args=(s,step,out,cfg),daemon=True); self.thread.start(); return step['id']
    def execute(self,s,step,out,cfg):
        try:
            with resource(self.root) as fd:
                self.compute_fd=fd
                result=self.run_tool(s,step['tool'],out,cfg)
            step['result']=result; step['status']='COMPLETED'; s['status']='READY'; s['artifacts'][step['tool']]=result
            if result.get('status') in ('CANCELLED','FAILED','STOPPED','REVIEW_REQUIRED'): step['status']=result['status']; s['status']=result['status']
        except Exception as ex:
            step['status']='FAILED'; s['status']='FAILED'; s['error']=str(ex); step['error']=str(ex)
        finally:
            step['finished']=e.now(); self.store(s)
    def run_tool(self,s,tool,out,cfg):
        if tool=='literature':
            q=str(cfg.get('query') or s['compound']); rows,raw,url=e.search(q, min(50,int(cfg.get('limit',20))))
            e.write_new(out/'response.json',raw); e.save(out/'search.json',{'query':q,'url':url,'count':len(rows),'sha256':b.sha(out/'response.json')}); return {'path':str(out),'count':len(rows),'articles':[{'index':i,'title':r.get('title'),'doi':r.get('doi'),'pmid':r.get('pmid'),'open_access':r.get('isOpenAccess')} for i,r in enumerate(rows)],'sha256':b.sha(out/'response.json')}
        if tool=='acquire':
            prior=s['artifacts'].get('literature')
            if not prior: raise ValueError('Run literature search first')
            p=Path(prior['path'])/'response.json'
            if b.sha(p)!=prior['sha256']: raise ValueError('Search archive changed')
            rows=b.read(p).get('resultList',{}).get('result',[]); index=cfg.get('index')
            if type(index)!=int or not 0<=index<len(rows): raise ValueError('Select valid zero-based article index')
            src=e.fetch_article(self.bio,rows[index],cfg.get('full') is True); m,blocks=e.load_source(src)
            return {'id':src.name,'path':str(src),'blocks':[{'id':x['id'],'locator':x['locator'],'characters':len(x['text'])} for x in blocks],'sha256':m['raw_sha256']}
        if tool=='extract':
            src=child(self.bio/'sources',cfg['source']); ids=cfg['blocks']
            if not isinstance(ids,list) or not ids or any(not isinstance(x,str) for x in ids): raise ValueError('Select source block IDs')
            records=e.propose(src,ids,cfg['model'],self.bio/'proposals'/out.name)
            return {'id':out.name,'count':len(records),'path':str(self.bio/'proposals'/out.name),'scope':'Unreviewed proposal; review before snapshot'}
        if tool=='review':
            proposal=child(self.bio/'proposals',cfg['proposal']); prop=b.read(proposal/'proposal.json'); src=child(self.bio/'sources',prop['source_id']); m,_=e.load_source(src)
            if m['raw_sha256']!=prop['source_hash']: raise ValueError('Source changed')
            records=cfg.get('records',prop['records'])
            if cfg.get('primary') is not True or cfg.get('condition_complete') is not True or cfg.get('quote_reviewed') is not True: raise ValueError('Explicit source, arm, endpoint and condition review required')
            r=e.review(src,records,s['reviewer'],True,cfg['split'],self.bio/'reviews'/out.name,True,True)
            return {'id':out.name,'path':str(self.bio/'reviews'/out.name/'review.json'),'count':len(r['records']),'sha256':b.sha(self.bio/'reviews'/out.name/'review.json')}
        if tool=='dock':
            rec=child(self.v07/'receptor_preparation',cfg['receptor']); lig=child(self.v07/'ligand_preparation',cfg['ligand'])
            if not str(cfg.get('rationale','')).strip() or cfg.get('identity_reviewed') is not True: raise ValueError('Confirm receptor, ligand, chemical state and box review')
            spec={'receptor':str(rec),'ligand':str(lig),'root':str(self.v07/'unified_runs'),'center':cfg['center'],'size':cfg['size'],'rationale':cfg['rationale'],'hashes':{str(p):b.sha(p) for p in (rec/'manifest.json',rec/'cleaned.pdb',rec/'receptor.pdbqt',lig/'manifest.json',lig/'ligand.pdbqt')}}
            e.save(out/'task.json',spec); exe=Path(os.getenv('ARLAB_DOCK_PYTHON',sys.executable))
            if not exe.is_file(): raise ValueError('Docking Python missing; configure ARLAB_DOCK_PYTHON')
            return self.worker(exe,'dock_worker.py',out)
        if tool in ('fresh_md','benchmark'):
            run=self.docking_path(cfg['dock_run'])
            spec={'tool':tool,'run':str(run),'md':str(self.md),'manifest_sha256':b.sha(run/'manifest.json'),'pose':cfg.get('pose',1),'steps':cfg.get('steps',5000),'interval':cfg.get('interval',100),'seed':cfg.get('seed',42),'model':cfg.get('model') or None,'reference':str(self.v07/'benchmark_1iep'/'1iep_ligand.sdf'),'rationale':cfg.get('rationale',''),'forcefield':cfg.get('forcefield','openff-2.2.1')}
            if cfg.get('identity_reviewed') is not True or not str(spec['rationale']).strip(): raise ValueError('Explicit pose/receptor/reference review and rationale required')
            if tool=='fresh_md': self.gpu_check()
            e.save(out/'task.json',spec); return self.worker(sys.executable,'md_worker.py',out)
        if tool=='compare':
            ids=cfg['runs']
            if not isinstance(ids,list) or not 2<=len(ids)<=10 or len(set(ids))!=len(ids): raise ValueError('Choose 2–10 distinct runs')
            paths=[child(self.md/'complex_md_runs',x) for x in ids]
            stride=cfg.get('stride',1)
            if type(stride)!=int or not 1<=stride<=10000: raise ValueError('Invalid stride')
            for x in paths: b.verified_outputs(x,b.read(x/'manifest.json'))
            e.save(out/'task.json',{'tool':'compare','runs':[str(x) for x in paths],'hashes':[b.sha(x/'manifest.json') for x in paths],'md':str(self.md),'stride':stride}); return self.worker(sys.executable,'md_worker.py',out)
        if tool in ('dynamic','extended','endpoint','extend','production','concatenate','molecular_pipeline','replicate','autonomous_md'):
            run=child(self.md/'complex_md_runs',cfg['run']); m=b.read(run/'manifest.json'); b.verified_outputs(run,m)
            if tool in ('extend','production','replicate'): self.gpu_check()
            if tool=='autonomous_md' and (not str(cfg.get('rationale','')).strip() or type(cfg.get('rounds'))!=int or not 1<=cfg['rounds']<=5 or type(cfg.get('frames'))!=int or not 1<=cfg['frames']<=10000 or cfg['frames']*m['config']['interval']>500000): raise ValueError('Require rationale and bounded MD loop: 1–5 rounds, ≤500k production steps per round')
            if tool=='replicate' and (m['config']['steps']>500000 or m['config']['nvt']+m['config']['npt']>500000): raise ValueError('Source exceeds v1 replicate budget')
            stride=cfg.get('stride',1); steps=cfg.get('steps',5000)
            if type(stride)!=int or not 1<=stride<=10000 or type(steps)!=int or not 1<=steps<=500000: raise ValueError('Invalid compute budget')
            spec={'tool':tool,'run':str(run),'md':str(self.md),'stride':stride,'steps':steps,'manifest_sha256':b.sha(run/'manifest.json'),'interval':cfg.get('interval',500),'seed':cfg.get('seed',43),'include_endpoint':cfg.get('include_endpoint') is True,'model':cfg.get('model'),'rounds':cfg.get('rounds'),'frames':cfg.get('frames'),'rationale':cfg.get('rationale','')}; e.save(out/'task.json',spec)
            return self.worker(sys.executable,'md_worker.py',out)
        if tool=='guided_pipeline':
            # All inputs and optional identity mapping are approved together. Save each completed stage before the next.
            if cfg.get('freeze_snapshot') is True and (cfg.get('identity_reviewed') is not True or not str(cfg.get('target','')).strip()): raise ValueError('Reviewed molecular identity mapping required before automatic snapshot')
            run=child(self.md/'complex_md_runs',cfg['run']); stage=out/'molecular'; stage.mkdir(); results={}
            step=s['steps'][-1]; step['substeps']=[]
            def record(name,value):
                step['substeps'].append({'tool':name,'status':'COMPLETED','result':value,'finished':e.now()}); self.store(s)
            results['molecular']=self.run_tool(s,'molecular_pipeline',stage,cfg); record('molecular_pipeline',results['molecular'])
            if cfg.get('freeze_snapshot') is True:
                stage=out/'snapshot'; stage.mkdir(); sc=dict(cfg,kind='observed',dynamic=results['molecular']['dynamic']['id'],endpoint=(results['molecular'].get('endpoint') or {}).get('id',''))
                results['snapshot']=self.run_tool(s,'snapshot',stage,sc); record('snapshot',results['snapshot'])
            e.save(out/'pipeline.json',results); results['path']=str(out/'pipeline.json'); results['sha256']=b.sha(out/'pipeline.json'); return results
        if tool=='snapshot':
            mapping=None
            if cfg.get('run'):
                run=child(self.md/'complex_md_runs',cfg['run']); paths={}
                for k in ('dynamic','endpoint'):
                    if cfg.get(k): paths[k]=child(self.md/('dynamic_interactions' if k=='dynamic' else 'mmgbsa'),cfg[k])
                mapping=b.molecular(run,s['compound'],str(cfg.get('target','')),s['reviewer'],cfg.get('identity_reviewed'),paths.get('dynamic'),paths.get('endpoint'))
            dest=self.lab.root/'snapshots'/e.uid(); p=b.snapshot(self.bio,s['compound'],cfg.get('kind','observed'),dest,mapping)
            e.save(out/'graph.json',b.graph(p)); return {'id':p.name,'origin':'v099','path':str(p),'sha256':b.sha(p/'manifest.json'),'graph':str(out/'graph.json')}
        if tool in ('virtual_lab','replay_pipeline'):
            cfg=dict(cfg,reviewer=s['reviewer'],objective=s['objective']); p=self.lab.snapshot(cfg['origin'],cfg['snapshot']); m,_,_=b.load_snapshot(p)
            if m['compound']!=s['compound']: raise ValueError('Project and snapshot compound mismatch')
            rid=self.lab.start(cfg); e.save(out/'lab_run.json',{'run_id':rid})
            self.lab.thread.join(); state=self.lab.view(); rp=self.lab.root/'runs'/rid/'report.json'
            result={'status':state['status'],'run_id':rid,'path':str(rp),'sha256':b.sha(rp),'rounds':len(state['results'])}
            if tool=='replay_pipeline':
                graph=b.graph(p); e.save(out/'graph.json',graph)
                summary={'project':s['id'],'objective':s['objective'],'compound':s['compound'],'reviewer':s['reviewer'],'snapshot_sha256':b.sha(p/'manifest.json'),'lab':result,'prior_steps':s['steps'][:-1],'scope':'Historical replay; no new wet-lab measurements or causal conclusions.'}
                e.save(out/'pipeline_report.json',summary); result['pipeline_report']=str(out/'pipeline_report.json'); result['pipeline_report_sha256']=b.sha(out/'pipeline_report.json')
            return result
        if tool=='report':
            report={'project':s['id'],'objective':s['objective'],'compound':s['compound'],'reviewer':s['reviewer'],'created':e.now(),'steps':[x for x in s['steps'] if x['tool']!='report'],'scope':'Computational research and historical replay only; not new wet-lab evidence. Association is not causality.'}
            e.save(out/'report.json',report); lines=['# ARLab v1.0 research report',s['objective'],'Compound: '+s['compound'],'Reviewer: '+s['reviewer'],report['scope'],'## Tool execution history']
            for x in report['steps']: lines.extend(['- '+x['tool']+': '+x['status'], '  '+json.dumps(x.get('result',{}),ensure_ascii=False)])
            e.write_new(out/'report.md','\n\n'.join(lines).encode()); return {'path':str(out/'report.json'),'sha256':b.sha(out/'report.json'),'markdown':str(out/'report.md')}
        raise ValueError('Unknown tool')
    def health(self):
        d={'server':'ONLINE','gpu_coordination':'v1 advisory lock only','active_project_tool':bool(self.thread and self.thread.is_alive()),'virtual_lab':self.lab.view()['status']}
        try: d['ollama']={'status':'ONLINE','models':e.models(),'loaded':[m.get('name') for m in json.loads(e.get(e.OLLAMA+'api/ps',timeout=5)).get('models',[])]}
        except Exception as ex: d['ollama']={'status':'UNAVAILABLE','error':str(ex)}
        try: d['gpu']=subprocess.check_output(['nvidia-smi','--query-gpu=name,memory.used,memory.total','--format=csv,noheader'],text=True,timeout=3).strip()
        except Exception as ex: d['gpu']='Unavailable: '+str(ex)
        return d
    def gpu_check(self):
        # Fail closed if server/model residency cannot be determined.
        ps=json.loads(e.get(e.OLLAMA+'api/ps',timeout=5))
        if ps.get('models'): raise ValueError('Unload Ollama models before GPU MD (ollama stop MODEL)')
    def worker(self,exe,name,out):
        env=dict(os.environ); env['PATH']=str(Path(exe).parent)+os.pathsep+env.get('PATH','')
        with (out/'worker.log').open('wb') as log:
            proc=subprocess.run([str(exe),str(Path(__file__).with_name(name)),str(out/'task.json')],stdout=log,stderr=subprocess.STDOUT,env=env,pass_fds=(self.compute_fd,))
        if proc.returncode: raise ValueError('Worker failed; inspect '+str(out/'worker.log'))
        return b.read(out/'worker_result.json')
    def direct_lab(self,cfg):
        with self.lock:
            if self.thread and self.thread.is_alive(): raise ValueError('Unified research tool busy')
            lock=resource(self.root); lock.__enter__()
            try: rid=self.lab.start(cfg)
            except BaseException: lock.__exit__(None,None,None); raise
            thread=self.lab.thread
            def release():
                try: thread.join()
                finally: lock.__exit__(None,None,None)
            threading.Thread(target=release,daemon=True).start(); return rid
    def cancel(self):
        # Only virtual lab supports safe cancellation. MD worker is not killed mid-write.
        self.lab.cancel()
