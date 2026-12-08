import os,json
from pathlib import Path
import streamlit as st
import evidence as e
import bridge as b
BIO=Path(os.getenv('ARLAB_BIO_ROOT','/mnt/arlab/results/arlab_v09'))
MD=Path(os.getenv('ARLAB_MD_ROOT','/mnt/arlab/results/arlab_v08'))
ROOT=BIO/'v097'
st.set_page_config(page_title='ARLab v0.9.7',layout='wide')
st.title('ARLab v0.9.5–0.9.7 | Cross-scale Research & Replay')
st.caption('Historical research only • no physical equipment control • computational evidence is not biological efficacy')
mode=st.sidebar.radio('Workspace',['Evidence integration','Research design / replay','Saved results'])
def folders(root,file): return sorted(p.parent for p in root.glob('*/'+file))
try:
    if mode=='Evidence integration':
        if st.button('Create isolated synthetic demo dataset'):
            p=ROOT/'demo_sources'/e.uid(); p.mkdir(parents=True)
            for split,idx in [('development',0),('holdout',1)]:
                # Distinct synthetic studies; both retain complete source, with one reviewed arm each.
                src=e.create_source(p,{'study_id':'DEMO-97-'+split,'locator':'bundled-demo','title':'Synthetic software test'},Path(__file__).with_name('demo.txt').read_bytes(),'text',True)
                rec=json.loads(Path(__file__).with_name('demo_records.json').read_text())[idx]
                e.review(src,[rec],'synthetic fixture',True,split,p/'reviews'/e.uid(),True,True)
            dest=b.snapshot(p,'DEMO compound','synthetic_demo',ROOT/'snapshots'/e.uid()); st.success(str(dest))
        compound=st.text_input('Exact reviewed compound name','Kartogenin'); kind=st.selectbox('Data kind',['observed','synthetic_demo']); reviewer=st.text_input('Reviewer ID')
        mapping=None
        use_md=st.checkbox('Attach existing computational evidence',disabled=kind!='observed')
        if use_md and kind=='observed':
            runs=folders(MD/'complex_md_runs','manifest.json'); run=st.selectbox('Complex MD run',runs,index=None)
            target=st.text_input('Reviewed receptor/target identity (include domain or PDB ID)')
            dyn=st.selectbox('Dynamic analysis (optional)',[None]+folders(MD/'dynamic_interactions','report.json'))
            energy=st.selectbox('Endpoint analysis (optional)',[None]+folders(MD/'mmgbsa','report.json'))
            approved=st.checkbox('I verified the compound, chemical state and receptor identity')
        else: run=None
        if st.button('Freeze reviewed evidence snapshot'):
            if use_md and kind=='observed':
                if run is None: raise ValueError('Choose an MD run')
                mapping=b.molecular(run,compound,target,reviewer,approved,dyn,energy)
            dest=b.snapshot(BIO,compound,kind,ROOT/'snapshots'/e.uid(),mapping); st.success(str(dest))
    elif mode=='Research design / replay':
        snaps=folders(ROOT/'snapshots','manifest.json')
        if not snaps: st.info('Create an evidence snapshot first'); st.stop()
        snap=st.selectbox('Evidence snapshot',snaps); m,_,_=b.load_snapshot(snap)
        st.json({k:v for k,v in m.items() if k!='mapping'}); ev=b.public_evidence(snap)
        with st.expander('Development-only evidence / molecular associations'): st.json(ev); st.json(b.graph(snap))
        split=st.radio('Replay split',['holdout','development']); cat=b.catalog(snap,split)
        st.caption('Catalog exposes available condition metadata, not outcomes. Holdout is logical separation, not access control.')
        ids=st.multiselect('Approved candidate queries',[x['id'] for x in cat],format_func=lambda k: k+' | '+next(x['query']['endpoint']+' | '+str(x['conditions']) for x in cat if x['id']==k))
        st.json([x for x in cat if x['id'] in ids]); objective=st.text_area('Research objective','Evaluate whether reviewed historical evidence supports a testable biological hypothesis.')
        model=st.text_input('Ollama model','qwen3:30b-a3b-instruct-2507-q4_K_M'); reviewer=st.text_input('Reviewer ID'); rounds=st.number_input('Maximum rounds',1,5,1)
        adaptive=st.checkbox('Feed prior replay outcomes to next decision (development only)',disabled=split=='holdout') if split=='development' else False
        approved=st.checkbox('Approve listed queries and bounded historical replay; not a new experiment')
        if st.button('Start bounded historical replay'):
            with st.spinner('Local research decisions and exact historical replay'):
                report=b.loop(snap,split,ids,int(rounds),objective,model,reviewer,approved,ROOT/'loops'/e.uid(),adaptive)
            st.json(report)
    else:
        files=folders(ROOT/'loops','report.json')
        if files:
            p=st.selectbox('Research loop',files); st.json(b.read(p/'plan.json')); st.json(b.read(p/'report.json')); st.download_button('Download report',(p/'report.json').read_bytes(),'report.json')
        else: st.info('No completed or failed loop reports yet')
except Exception as exc:
    st.error(str(exc)); st.caption('If Ollama is unavailable, check curl http://127.0.0.1:11434/api/tags. No physical experiment was initiated.')
