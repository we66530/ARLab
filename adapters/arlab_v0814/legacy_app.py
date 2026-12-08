import os,json
from pathlib import Path
import streamlit as st
import pandas as pd
from workflow import read_run,extend,replicate,compare,propose,segment_bounds
from base_md import sha
from dynamic import analyze
ROOT=Path(os.getenv('ARLAB_MD_ROOT','/mnt/arlab/results/arlab_v08')); RUNS=ROOT/'complex_md_runs'
st.set_page_config(page_title='ARLab v0.8.10',layout='wide'); st.title('ARLab v0.8.8–0.8.10 | MD Research Control')
st.warning('Exploratory MD only. Independent replicates are not checkpoint continuations. No binding affinity or efficacy conclusions.')
paths=[]; diagnostics=[]
for p in sorted(RUNS.glob('*/manifest.json')):
    try:
        m=json.loads(p.read_text()); ok=m.get('status')=='COMPLETE' and all((p.parent/k).is_file() for k in ('checkpoint.chk','trajectory.dcd','system.xml','integrator.xml','topology.pdb'))
        diagnostics.append({'run':p.parent.name,'status':m.get('status'),'eligible':ok,'parent':m.get('parent_run','')})
        if ok: paths.append(p.parent)
    except Exception as e: diagnostics.append({'run':p.parent.name,'error':str(e)})
with st.expander('Run discovery / diagnostics'): st.dataframe(diagnostics)
if not paths: st.info('Complete a v0.8.3 complex MD run first.'); st.stop()
page=st.sidebar.radio('Workflow',['Autonomous MD agent','Independent replicate','Replicate comparison','Checkpoint continuation'])
if page=='Replicate comparison':
    selected=st.multiselect('Independent runs (matching settings, different seeds)',paths,format_func=lambda p:p.name)
    discard=st.number_input('Discard frames per run',0,100000,0); stride=st.number_input('Stride',1,1000,1)
    if st.button('Compare replicates'):
        try:
            with st.spinner('Analyzing independent trajectories'): out=compare(selected,ROOT/'replicate_comparison',discard,stride)
            st.session_state['comparison']=str(out)
        except Exception as e: st.exception(e)
    if st.session_state.get('comparison'):
        out=Path(st.session_state['comparison']); st.caption(str(out)); st.dataframe(pd.read_csv(out/'replicates.csv')); table=pd.read_csv(out/'residue_summary.csv'); st.dataframe(table); st.bar_chart(table.set_index('residue')['contact_pct_mean']); st.download_button('Residue summary CSV',(out/'residue_summary.csv').read_bytes(),'residue_summary.csv')
    st.stop()
selected=st.selectbox('Source complex MD run',paths,format_func=lambda p:p.name)
try: m=read_run(selected)
except Exception as e: st.error(str(e)); st.stop()
st.json({'ligand':m.get('ligand_identity'),'config':m['config'],'start_step':m.get('start_step',0),'end_step':m.get('end_step',m['config']['steps']),'parent':m.get('parent_run')})
key=sha(selected/'manifest.json'); interval=m['config']['interval']
if page=='Autonomous MD agent':
    model=st.text_input('Local Ollama model','qwen3:30b-a3b-instruct-2507-q4_K_M')
    analyses=[]
    for p in (ROOT/'dynamic_interactions').glob('*/report.json'):
        try:
            r=json.loads(p.read_text())
            if r.get('status')=='COMPLETE' and r.get('manifest_sha256')==key: analyses.append(p.parent)
        except Exception: pass
    if st.button('Generate dynamic analysis for this run'):
        try:
            with st.spinner('Analyzing'): analyze(selected,ROOT/'dynamic_interactions')
            st.rerun()
        except Exception as e: st.exception(e)
    if not analyses: st.info('Generate analysis or use v0.8.7 first.'); st.stop()
    a=st.selectbox('Evidence analysis',analyses,format_func=lambda p:p.name)
    if st.button('Ask Qwen for next action'):
        try:
            with st.spinner('Local AI evaluation'): d=propose(selected,a,model,ROOT/'md_agent_runs')
            st.session_state['proposal']=(key,str(a),d)
        except Exception as e: st.exception(e)
    proposal=st.session_state.get('proposal')
    if not proposal or proposal[:2]!=(key,str(a)): st.stop()
    d=proposal[2]; st.json(d); action=d['action']
    if action=='REQUIRE_HUMAN_REVIEW': st.stop()
else: action='REPLICATE_MD' if page=='Independent replicate' else 'EXTEND_MD'
with st.form('execute'):
    if action=='EXTEND_MD':
        frames=st.number_input('Frames per checkpoint segment',1,min(10000,5000000//interval),min(50,5000000//interval)); count=st.number_input('Number of sequential segments',1,20,1); steps=int(frames)*interval
        st.write('Additional production ns:',steps*count*m['config']['timestep']/1e6)
    else: seed=st.number_input('Independent seed',1,2147483646,min(m['config']['seed']+1,2147483646))
    rationale=st.text_area('Scientific rationale / review'); approved=st.checkbox('I reviewed inputs, protocol and execution budget'); go=st.form_submit_button('Execute approved action')
if go:
    if not approved or not rationale.strip(): st.error('Review and rationale required'); st.stop()
    try:
        if sha(selected/'manifest.json')!=key: raise ValueError('Source changed')
        audit=ROOT/'md_agent_runs'/__import__('uuid').uuid4().hex[:16]; audit.mkdir(parents=True); (audit/'approval.json').write_text(json.dumps({'source':str(selected),'source_hash':key,'action':action,'rationale':rationale,'proposal':proposal[2] if page=='Autonomous MD agent' else None,'settings':{'steps':steps,'segments':count} if action=='EXTEND_MD' else {'seed':seed}},indent=2))
        if action=='EXTEND_MD':
            parent=selected
            for i in range(count):
                with st.spinner(f'Segment {i+1}/{count}'): out,r=extend(parent,RUNS,steps,True)
                st.write(str(out),r['status']); (audit/f'segment_{i+1}.json').write_text(json.dumps({'run':str(out),'status':r['status']}))
                if r['status']!='COMPLETE': st.json(r); break
                parent=out
        else:
            with st.spinner('Fresh parameterization, equilibration and production'): out,r=replicate(selected,RUNS,int(seed),True)
            (audit/'result.json').write_text(json.dumps({'run':str(out),'status':r['status']})); st.json(r)
    except Exception as e: st.exception(e)
