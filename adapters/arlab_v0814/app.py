import os,json
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st
from base_md import sha
from workflow import read_run
ROOT=Path(os.getenv('ARLAB_MD_ROOT','/mnt/arlab/results/arlab_v08')); RUNS=ROOT/'complex_md_runs'
st.set_page_config(page_title='ARLab v0.8.14',layout='wide')
st.title('ARLab v0.8.11–0.8.14 | Molecular Research Loop')
st.warning('Exploratory calculations only. Endpoint scores are not binding free energies; short MD and contacts do not establish efficacy.')
page=st.sidebar.radio('Workflow',['MM/GBSA','Extended fingerprint','Production MD','Trajectory concatenation','Autonomous research loop','Saved results'])
paths=[]; diagnostics=[]
for p in sorted(RUNS.glob('*/manifest.json')):
    try:
        m=json.loads(p.read_text()); ok=m.get('status')=='COMPLETE' and all((p.parent/k).is_file() for k in ('checkpoint.chk','trajectory.dcd','system.xml','integrator.xml','topology.pdb','prepared_ligand.sdf'))
        diagnostics.append({'run':p.parent.name,'status':m.get('status'),'eligible':ok})
        if ok: paths.append(p.parent)
    except Exception as e: diagnostics.append({'run':p.parent.name,'error':str(e)})
with st.expander('Run diagnostics'): st.dataframe(diagnostics)
if page=='Saved results':
    files=[]
    for folder,pattern in [('mmgbsa','*/report.json'),('dynamic_interactions','*/chemical/report.json'),('concatenated_md','*/manifest.json'),('research_loops','*/report.json')]: files.extend((ROOT/folder).glob(pattern))
    if not files: st.info('No results yet.'); st.stop()
    p=st.selectbox('Report',files,format_func=lambda x:str(x.relative_to(ROOT))); st.json(json.loads(p.read_text()))
    for f in p.parent.glob('*.csv'): st.write(f.name); st.dataframe(pd.read_csv(f)); st.download_button(f'Download {f.name}',f.read_bytes(),f.name,key=str(f))
    st.stop()
if page in ('MM/GBSA','Extended fingerprint'):
    paths+= [p.parent for p in (ROOT/'concatenated_md').glob('*/manifest.json') if json.loads(p.read_text()).get('status')=='COMPLETE']
if not paths: st.info('Complete a complex MD run in v0.8.3 first.'); st.stop()
source=st.selectbox('Source run',paths,format_func=lambda p:str(p.relative_to(ROOT)))
try:
    if source.parent==RUNS: m=read_run(source)
    else:
        from dynamic import inspect
        m,*_=inspect(source)
except Exception as e: st.error(str(e)); st.stop()
st.json({'ligand':m.get('ligand_identity'),'config':m['config'],'scope':m.get('scope'),'parent':m.get('parent_run')})
if page in ('MM/GBSA','Extended fingerprint','Autonomous research loop'):
    discard=st.number_input('Discard initial frames',0,1000000,0); stride=st.number_input('Frame stride',1,1000,1)
if page=='MM/GBSA':
    maxframes=st.number_input('Maximum sampled frames',1,500,20); platform=st.selectbox('Energy evaluation platform',['CPU','CUDA']); st.caption('Single connected receptor only. Original MM nonbonded parameters + OBC2/ACE, dielectric 1/78.5, zero implicit salt screening; no entropy.')
    go=st.button('Calculate endpoint energies')
elif page=='Extended fingerprint': go=st.button('Analyze extended fingerprint')
elif page=='Production MD':
    st.info('New independent simulation; 100 ps restrained NVT + four 100 ps NPT stages (5, 1, 0.2, 0 kcal/mol/A²), then unrestrained production. Uses source chemical state and force field.')
    steps=st.number_input('Production steps',100,5000000,50000,100); interval=st.number_input('Report interval',1,100000,500); seed=st.number_input('Seed',1,2147483646,43); approved=st.checkbox('Reviewed structure, chemical state, protocol and budget'); go=st.button('Start production protocol',disabled=not approved)
elif page=='Trajectory concatenation':
    from production import lineage
    try:
        ps,ms,end=lineage(source); st.dataframe([{'run':p.name,'steps':x['config']['steps']} for p,x in zip(ps,ms)]); st.write('Cumulative production ns:',end*m['config']['timestep']/1e6)
    except Exception as e: st.error(str(e)); st.stop()
    go=st.button('Concatenate verified lineage')
else:
    from loop import health,budget
    try: models=health()
    except Exception as e: st.error(str(e)); st.stop()
    if not models: st.error('No local model installed'); st.stop()
    preferred='qwen3:30b-a3b-instruct-2507-q4_K_M'; model=st.selectbox('Ollama model',models,index=models.index(preferred) if preferred in models else 0)
    rounds=st.number_input('Maximum additional MD rounds',1,5,2); interval=m['config']['interval']; frames=st.number_input('Frames per extension',1,min(10000,5000000//interval),min(50,5000000//interval)); rep=st.checkbox('Allow independent replicate (original run only)'); energy=st.checkbox('Include endpoint energy screening (10 frames per round)'); rationale=st.text_area('Scientific rationale'); approved=st.checkbox('Approve all actions within stated budget; other dashboards must not run GPU jobs concurrently'); st.write('Additional production step cap:',budget(rounds,frames,interval)); st.caption('Replicates also repeat equilibration; maximum total integrator steps: '+str(budget(rounds,frames,interval)+(rounds*(m['config']['nvt']+m['config']['npt']) if rep else 0))); go=st.button('Start bounded research loop',disabled=not approved or not rationale.strip())
if go:
    try:
        with st.spinner('Running selected scientific computation'):
            if page=='MM/GBSA':
                from energetics import endpoint
                out=endpoint(source,ROOT/'mmgbsa',discard,stride,maxframes,platform)
            elif page=='Extended fingerprint':
                from chemistry import extended
                out=extended(source,ROOT/'dynamic_interactions',discard,stride)/'chemical'
            elif page=='Production MD':
                from production import production
                out,r=production(source,RUNS,steps,interval,seed,approved); st.json(r)
            elif page=='Trajectory concatenation':
                from production import concatenate
                out=concatenate(source,ROOT/'concatenated_md')
            else:
                from loop import run_loop
                out,r=run_loop(source,ROOT,model,rounds,frames,approved,rationale,rep,energy,discard,stride); st.json(r)
        st.session_state['last']=(page,str(out))
    except Exception as e: st.error(str(e)); st.stop()
if st.session_state.get('last',(None,None))[0]==page:
    out=Path(st.session_state['last'][1]); st.caption(str(out)); p=out/'report.json'
    if p.exists(): st.json(json.loads(p.read_text()))
    for f in out.glob('*.csv'):
        df=pd.read_csv(f); st.write(f.name); st.dataframe(df); st.download_button('Download '+f.name,f.read_bytes(),f.name,key=str(f))
        if f.name=='energies.csv': st.line_chart(df.set_index('time_ps')['delta_endpoint_kcal_mol'])
        if f.name=='residues.csv': st.bar_chart(df.sort_values('salt_bridge_pct',ascending=False).head(20).set_index('residue')['salt_bridge_pct'])
    if (out/'fingerprint.npz').exists():
        from dynamic import jaccard
        b=np.load(out/'fingerprint.npz',allow_pickle=False)['bits']; idx=np.linspace(0,len(b)-1,min(len(b),200),dtype=int); st.write('Temporal Jaccard (up to 200 sampled frames)'); st.dataframe(pd.DataFrame(jaccard(b[idx])))
