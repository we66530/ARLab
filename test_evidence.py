import csv, io, json
from pathlib import Path
import pytest
import evidence as e

TEXT='SYNTHETIC SOFTWARE TEST ONLY. DEMO compound, DEMO cells, DEMO species. DEMO assay. Arm A. Dose 1 µM for 24 h. normalized signal: 1.4 arbitrary unit.'
def source(tmp): return e.create_source(tmp,{'study_id':'DEMO','locator':'fixture','title':'demo'},TEXT.encode(),'text',True)
def record():
    f={k:'' for k in e.FIELDS_TEXT}; f.update(compound='DEMO compound',cell_type='DEMO cells',species='DEMO species',assay='DEMO assay',arm='Arm A',dose='1',dose_unit='µM',duration='24',duration_unit='h',endpoint='normalized signal',value='1.4',unit='arbitrary unit')
    return {'category':'dose_response','fields':f,'evidence':[{'field':k,'block_id':'B0001','quote':TEXT} for k,v in f.items() if v]}
def test_review_export(tmp_path):
    p=source(tmp_path); e.review(p,[record()],'tester',True,'holdout',tmp_path/'reviews'/'A',True,True)
    rows=e.collect(tmp_path); text,bad=e.export_replay(rows); parsed=list(csv.DictReader(io.StringIO(text)))
    assert not bad and list(parsed[0])==e.FIELDS and parsed[0]['value']=='1.4' and parsed[0]['data_kind']=='synthetic_demo'
    assert rows[0]['dose_uM']==1

def test_fabricated_quote(tmp_path):
    p=source(tmp_path); _,b=e.load_source(p); r=record(); r['evidence'][0]['quote']='invented'
    with pytest.raises(ValueError): e.validate([r],b)

def test_fabricated_value(tmp_path):
    p=source(tmp_path); _,b=e.load_source(p); r=record(); r['fields']['value']='1.5'
    with pytest.raises(ValueError): e.validate([r],b)

def test_partial_number():
    f={k:'' for k in e.FIELDS_TEXT}; f['value']='1'; r={'category':'other','fields':f,'evidence':[{'field':'value','block_id':'B','quote':'value 1e3'}]}
    with pytest.raises(ValueError): e.validate([r],[{'id':'B','text':'value 1e3'}])

def test_demo_guard(tmp_path):
    with pytest.raises(ValueError): e.create_source(tmp_path,{},TEXT.encode(),'text',False)

def test_source_tamper(tmp_path):
    p=source(tmp_path); (p/'source.raw').write_text('changed')
    with pytest.raises(ValueError): e.load_source(p)

def test_approval(tmp_path):
    p=source(tmp_path)
    with pytest.raises(ValueError): e.review(p,[record()],'tester',False,'development',tmp_path/'r',True,True)

def test_split(tmp_path):
    p=source(tmp_path)
    for i,s in enumerate(['development','holdout']): e.review(p,[record()],'tester',True,s,tmp_path/'reviews'/str(i),True,True)
    with pytest.raises(ValueError): e.export_replay(e.collect(tmp_path))

def test_no_primary_export(tmp_path):
    p=source(tmp_path); e.review(p,[record()],'tester',True,'development',tmp_path/'reviews'/'A',False,True)
    text,bad=e.export_replay(e.collect(tmp_path)); assert bad and len(list(csv.DictReader(io.StringIO(text))))==0

def test_dose():
    assert e.normalized_dose({'dose':'500','dose_unit':'nM'})==.5
    assert e.normalized_dose({'dose':'10','dose_unit':'mg/mL'}) is None

def test_xml():
    raw=b'<article><body><sec><title>Results</title><p>Value <italic>1.4</italic>.</p><table-wrap id="T1"><caption><p>Assay</p></caption><table><tr><th>Dose</th><th>Value</th></tr><tr><td>1</td><td>2</td></tr></table></table-wrap></sec><ref-list><p>IGNORE</p></ref-list></body></article>'
    b=e.blocks_xml(raw); assert len(b)==2 and '1.4' in b[0]['text'] and 'Dose | Value' in b[1]['text'] and '1 | 2' in b[1]['text']

def test_missing_citation(tmp_path):
    _,b=e.load_source(source(tmp_path)); r=record(); r['evidence'].pop()
    with pytest.raises(ValueError): e.validate([r],b)

def test_gene_qualitative(tmp_path):
    p=e.create_source(tmp_path,{'study_id':'S','locator':'S','title':'S'},b'SOX9 increased.','text',True); _,b=e.load_source(p)
    f={k:'' for k in e.FIELDS_TEXT}; f.update(gene='SOX9',direction='increased'); r={'category':'gene_expression','fields':f,'evidence':[{'field':k,'block_id':'B0001','quote':'SOX9 increased.'} for k in ('gene','direction')]}
    assert e.validate([r],b)

def test_duplicate_export(tmp_path):
    p=source(tmp_path); e.review(p,[record(),record()],'tester',True,'development',tmp_path/'reviews'/'A',True,True)
    text,bad=e.export_replay(e.collect(tmp_path)); assert len(bad)==1 and len(list(csv.DictReader(io.StringIO(text))))==1

def test_mock_ollama(tmp_path,monkeypatch):
    p=source(tmp_path); monkeypatch.setattr(e,'models',lambda:['test']); monkeypatch.setattr(e,'get',lambda *a,**k:json.dumps({'message':{'content':json.dumps({'records':[record()]})}}).encode())
    out=tmp_path/'proposals'/'A'; assert len(e.propose(p,['B0001'],'test',out))==1 and (out/'response.json').exists()
