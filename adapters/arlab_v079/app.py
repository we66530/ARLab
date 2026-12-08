from pathlib import Path
import os,json
import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import agent

st.set_page_config(page_title='ARLab v0.7.9',layout='wide')
st.title('ARLab v0.7.9 | Autonomous Molecular Agent')
st.caption('Local Qwen planner · bounded scientific tools · human review gates · no physical laboratory dispatch')
root=Path(os.environ.get('ARLAB_V07_ROOT','/mnt/arlab/results/arlab_v07')).resolve()
prank=os.environ.get('ARLAB_PRANK','/mnt/arlab/tools/p2rank_2.5.1/prank')
plip=os.environ.get('ARLAB_PLIP','/mnt/arlab/envs/arlab_plip/bin/plip')
with st.sidebar:
    st.header('Research runs')
    if st.button('New research run'): st.session_state.pop('agent_folder',None); st.rerun()
    saved=sorted((root/'agent_runs').glob('*/state.json'),reverse=True)
    if saved:
        file=st.selectbox('Saved run',saved,format_func=lambda x:x.parent.name)
        if st.button('Open saved run'): st.session_state['agent_folder']=str(file.parent); st.rerun()
    st.write('Data root:',str(root)); st.write('P2Rank:',prank); st.write('PLIP:',plip)
if 'agent_folder' not in st.session_state:
    try: models=agent.models()
    except Exception as e: st.error(f'Ollama unavailable: {e}'); st.stop()
    if not models: st.error('No local Ollama models installed'); st.stop()
    model=st.selectbox('Local model',models,index=models.index(agent.MODEL) if agent.MODEL in models else 0)
    benchmark=st.checkbox('Official 1IEP benchmark (skip discovery)',True)
    objective=st.text_area('Research objective', 'Recover the known Imatinib binding region in 1IEP without supplying crystal coordinates to pocket selection.' if benchmark else 'Investigate candidate Kartogenin binding regions in human FLNA; distinguish hypotheses from experimental evidence.',key=f'objective_{benchmark}')
    if st.button('Create research run'):
        f,s=agent.new(root,objective,model,benchmark); st.session_state['agent_folder']=str(f); st.rerun()
    st.stop()
folder=Path(st.session_state['agent_folder']); s=json.loads((folder/'state.json').read_text())
st.write('Run:',folder.name,' | Model:',s['model']); st.write(s['objective']); st.metric('Stage',s['stage'])
def perform(fn,*args):
    try:
        with st.spinner('Running scientific tools locally…'): fn(*args)
    except Exception as e:
        agent.event(folder,s,'error',str(e)); st.error(str(e)); return
    st.rerun()
if s['stage']=='NEW':
    if s['benchmark']:
        if st.button('Load official benchmark'): perform(agent.benchmark_inputs,root,folder,s)
    else:
        acc=st.text_input('Target canonical UniProt accession','P21333').strip().upper(); compound=st.text_input('Compound name','Kartogenin'); query=st.text_input('PubMed search query','kartogenin AND (filamin OR FLNA OR CBF)')
        if st.button('Discover evidence and propose candidates'): perform(agent.discover,root,folder,s,acc,compound,query)
if s['stage']=='DISCOVERED':
    st.subheader('Evidence & candidate decisions'); st.json(s['evidence']); st.json(s['protein_choice']); st.json(s['compound_choice'])
    pids=list(s['proteins']); cids=list(s['compounds']); pid=st.selectbox('Reviewed protein entity',pids,index=pids.index(s['protein_choice']['ids'][0]),format_func=lambda x:f"{x} | {s['proteins'][x]['protein']} | {s['proteins'][x]['chains']}")
    cid=st.selectbox('Reviewed compound CID',cids,index=cids.index(s['compound_choice']['ids'][0]),format_func=lambda x:f"{x} | {s['compounds'][x].get('Title','')} | {s['compounds'][x].get('InChIKey','')}")
    st.json(s['proteins'][pid]); st.json(s['compounds'][cid]); st.caption('Domain mapping: '+s['mapping']+' | '+s['mapping_status'])
    if st.button('Retrieve reviewed candidates'): perform(agent.retrieve,root,folder,s,pid,cid)
if s['stage']=='RETRIEVED':
    st.subheader('Preparation review'); st.write('Source:',s['source_protein'],s['source_ligand']); st.json(s['compounds'][s['cid']]); st.dataframe(s['chains']); st.dataframe(s['hetero']); st.warning('D10 removes nonstandard residues, waters, cofactors and unselected chains. D11 generates 3D and retains formal charge; no automatic pH optimization.')
    chains=st.multiselect('Selected chains',[c['chain'] for c in s['chains']]); approve=st.checkbox('I reviewed chain selection, removal list and ligand chemical state')
    if st.button('Prepare receptor and ligand',disabled=not(approve and chains)): perform(agent.prepare,root,folder,s,chains,approve)
if s['stage']=='PREPARED':
    st.write('Prepared protein:',s['protein']); st.write('Prepared ligand:',s['ligand']); approve=st.checkbox('Reviewed prepared inputs for pocket prediction')
    if st.button('Predict pockets and let Qwen select candidates',disabled=not approve): perform(agent.predict,root,folder,s,prank)
if s['stage']=='POCKETS':
    st.subheader('AI pocket proposal'); st.json(s['pocket_choice']); rows=s['candidates']; st.dataframe(pd.DataFrame(rows).drop(columns=['members'],errors='ignore'))
    ids=st.multiselect('Reviewed pockets (maximum 3)',[x['id'] for x in rows],default=s['pocket_choice']['ids'],max_selections=3)
    edge=st.slider('Box edge (Å)',12,40,20); cpu=st.slider('CPU threads',1,16,8); ex=st.slider('Exhaustiveness',1,64,32)
    try:
        import py3Dmol
        v=py3Dmol.view(width=850,height=500); v.addModel(Path(s['protein']).read_text(),'pdb'); v.setStyle({'cartoon':{'color':'spectrum'}})
        for x in rows:
            c=dict(zip('xyz',x['center'])); v.addSphere({'center':c,'radius':1.4,'color':'orange' if x['id'] in ids else 'cyan'})
            if x['id'] in ids: v.addBox({'center':c,'dimensions':dict(w=edge,h=edge,d=edge),'color':'yellow','opacity':.15})
        v.zoomTo(); components.html(v._make_html(),height=520)
    except Exception as e: st.warning(f'Viewer unavailable: {e}')
    rationale=st.text_area('Scientific rationale / reviewed boxes',s['pocket_choice']['rationale']); approve=st.checkbox('I reviewed all selected boxes, receptor assembly, chemical state and exploratory limitations')
    if st.button('Execute approved docking and PLIP',disabled=not(approve and ids and rationale.strip())): perform(agent.execute,root,folder,s,ids,edge,rationale,approve,plip,cpu,ex)
if s['stage']=='EXECUTING': st.warning('Execution started; if interrupted, inspect the saved outputs. This version does not automatically resume or repeat expensive jobs.')
if s['stage'] in ('RESULTS','COMPLETE'):
    st.subheader('Scientific results'); b=json.loads((Path(s['batch'])/'batch.json').read_text()); st.dataframe(b['results']); st.write('Batch:',s['batch']); st.write('PLIP:',s.get('interaction_status','not available'))
    if s.get('interaction_run'): st.json(json.loads((Path(s['interaction_run'])/'report.json').read_text()),expanded=False)
    if s['stage']=='RESULTS' and st.button('Ask Qwen to evaluate and propose next step'): perform(agent.evaluate,folder,s)
    if s['stage']=='COMPLETE': st.json(s.get('metrics',{})); st.json(s['evaluation']); st.warning('Computational hypotheses only; not measured binding or efficacy.')
with st.expander('Audit trail',expanded=False): st.json(s['events'])
st.download_button('Download run state JSON',(folder/'state.json').read_bytes(),file_name=f'{folder.name}.json')
