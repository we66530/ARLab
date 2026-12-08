import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'adapters'/'arlab_v0814'))
from dynamic import analyze,sha
p=Path(sys.argv[1]); c=json.loads(p.read_text()); root=Path(c['md']); tool=c['tool']
run=Path(c['run']) if 'run' in c else None
if run and sha(run/'manifest.json')!=c['manifest_sha256']: raise ValueError('Source changed')
def result(out,filename='report.json'):
    out=Path(out); report=out/filename; r=json.loads(report.read_text())
    if r.get('status')!='COMPLETE': raise ValueError(str(out)+': '+str(r.get('error','Incomplete output')))
    return {'id':out.name,'path':str(out),'sha256':sha(report),'status':'COMPLETE','metrics':{k:r[k] for k in ('frames_analyzed','any_contact_pct','any_hbond_pct','frames','mean_kcal_mol','sd_kcal_mol','production_ps','start_step','end_step','method','scope') if k in r}}
if tool=='dynamic': r=result(analyze(run,root/'dynamic_interactions',stride=c['stride']))
elif tool=='extended':
    from chemistry import extended
    r=result(extended(run,root/'dynamic_interactions',stride=c['stride']),'chemical/report.json')
elif tool=='endpoint':
    from energetics import endpoint
    r=result(endpoint(run,root/'mmgbsa',stride=c['stride'],max_frames=10,platform='CPU'))
elif tool=='extend':
    from workflow import extend
    out,_=extend(run,root/'complex_md_runs',c['steps'],reviewed=True); r=result(out,'manifest.json')
elif tool=='replicate':
    from workflow import replicate
    out,_=replicate(run,root/'complex_md_runs',c['seed'],reviewed=True); r=result(out,'manifest.json')
elif tool=='compare':
    from workflow import compare
    paths=[Path(x) for x in c['runs']]
    if any(sha(x/'manifest.json')!=h for x,h in zip(paths,c['hashes'])): raise ValueError('Source changed')
    r=result(compare(paths,root/'replicate_comparison',stride=c['stride']))
elif tool=='autonomous_md':
    import loop,urllib.request,time
    def unloaded():
        for _ in range(10):
            with urllib.request.urlopen('http://127.0.0.1:11434/api/ps',timeout=5) as f: loaded=json.load(f).get('models',[])
            if not loaded: return
            time.sleep(.5)
        raise ValueError('Ollama model remains loaded; stop it before GPU use')
    old=loop.extend
    def extend_checked(*a,**kw): unloaded(); return old(*a,**kw)
    loop.extend=extend_checked
    out,rep=loop.run_loop(run,root,c['model'],c['rounds'],c['frames'],True,c['rationale'],allow_replicate=False,energy=c['include_endpoint'],stride=c['stride'])
    r={'id':out.name,'path':str(out/'report.json'),'sha256':sha(out/'report.json'),'status':rep['status'],'rounds':len(rep['rounds']),'used_steps':rep.get('used_steps',0),'scope':'bounded latest-segment MD loop; independent replication not enabled'}
elif tool=='production':
    from production import production
    out,_=production(run,root/'complex_md_runs',c['steps'],c['interval'],c['seed'],True); r=result(out,'manifest.json')
elif tool=='concatenate':
    from production import concatenate
    r=result(concatenate(run,root/'concatenated_md'),'manifest.json')
elif tool=='fresh_md':
    from ligand import load_pose
    from complex_md import run as simulate
    if type(c['steps'])!=int or not 100<=c['steps']<=500000 or c['forcefield'] not in ('openff-2.2.1','gaff-2.11'): raise ValueError('Invalid MD budget or forcefield')
    source,mol,_=load_pose(run,c['pose']); config=dict(temperature=300.,padding=1.2,salt=.15,timestep=2,nvt=1000,npt=1000,steps=c['steps'],interval=c['interval'],seed=c['seed'],platform='CUDA',reviewed=True,ligand_ff=c['forcefield'],chemical_state='preserve',parameterize_only=False)
    out,_=simulate(source,mol,root/'complex_md_runs',config,{'docking_run':str(run),'docking_manifest_sha256':c['manifest_sha256'],'pose':c['pose'],'pose_sdf_sha256':sha(run/'poses.sdf'),'rationale':c['rationale']}); r=result(out,'manifest.json')
elif tool=='benchmark':
    from next_stage import benchmark
    rep=benchmark([run],Path(c['reference']),True,p.parent,model=c['model'],k=3)
    r={'path':str(p.parent/'benchmark.json'),'sha256':sha(p.parent/'benchmark.json'),'top1_success':rep['top1_success'],'topk_success':rep['topk_success'],'oracle_min_rmsd_A':rep['oracle_min_rmsd_A'],'ai_rmsd_A':rep['ai_rmsd_A'],'scope':rep['scope']}
elif tool=='molecular_pipeline':
    from chemistry import extended
    shared=extended(run,root/'dynamic_interactions',stride=c['stride']); r={'dynamic':result(shared),'extended':result(shared,'chemical/report.json')}
    if c['include_endpoint']:
        from energetics import endpoint
        r['endpoint']=result(endpoint(run,root/'mmgbsa',stride=c['stride'],max_frames=10,platform='CPU'))
    (p.parent/'pipeline.json').write_text(json.dumps(r)); r['path']=str(p.parent/'pipeline.json');r['sha256']=sha(r['path'])
else: raise ValueError('Unknown tool')
(p.parent/'worker_result.json').write_text(json.dumps(r))
