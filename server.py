from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from urllib.parse import urlsplit,parse_qs
from pathlib import Path
import json, os, re
from lab import Lab,demo
from orchestrator import Control,child
import evidence as e
import bridge as b
DATA=Path(os.getenv('ARLAB_DATA_ROOT',str(Path(__file__).resolve().parent/'data')))
BIO=Path(os.getenv('ARLAB_BIO_ROOT',str(DATA/'arlab_v09')))
class Handler(BaseHTTPRequestHandler):
    def reply(self,data,status=200):
        raw=json.dumps(data,ensure_ascii=False,allow_nan=False).encode(); self.send_response(status); self.send_header('Content-Type','application/json'); self.send_header('Cache-Control','no-store'); self.send_header('Content-Length',str(len(raw))); self.end_headers(); self.wfile.write(raw)
    def do_GET(self):
        try:
            u=urlsplit(self.path); q=parse_qs(u.query); lab=self.server.lab
            if u.path=='/api/control/health': data=self.server.control.health()
            elif u.path=='/api/control/inventory': data=self.server.control.inventory()
            elif u.path=='/api/control/projects': data=self.server.control.projects()
            elif u.path=='/api/control/proposal':
                prop=b.read(child(BIO/'proposals',q['id'][0])/'proposal.json'); source,blocks=e.load_source(child(BIO/'sources',prop['source_id'])); data={'proposal':prop,'source':source,'blocks':[x for x in blocks if x['id'] in prop['block_ids']]}
            elif u.path=='/api/control/project': data=self.server.control.get(q['id'][0])
            elif u.path=='/api/state': data=lab.view()
            elif u.path=='/api/snapshots': data=lab.snapshots()
            elif u.path=='/api/catalog': data=b.catalog(lab.snapshot(q['origin'][0],q['id'][0]),q['split'][0])
            elif u.path=='/api/runs': data=sorted(p.parent.name for p in (lab.root/'runs').glob('*/report.json'))
            elif u.path=='/api/report':
                ident=q['id'][0]
                if not re.fullmatch(r'[a-f0-9]{32}',ident): raise ValueError('Invalid report ID')
                data=b.read(lab.root/'runs'/ident/'report.json')
            else: return self.reply({'error':'Not found'},404)
            self.reply(data)
        except Exception as ex: self.reply({'error':str(ex)},400)
    def do_POST(self):
        try:
            if self.headers.get('Origin') not in (None,'http://127.0.0.1:5177','http://localhost:5177','http://127.0.0.1:8526'): raise ValueError('Local origin required')
            if self.headers.get('Content-Type','').split(';')[0]!='application/json': raise ValueError('JSON required')
            n=int(self.headers.get('Content-Length','0'))
            if not 0<n<=65536: raise ValueError('Invalid body size')
            cfg=json.loads(self.rfile.read(n)); lab=self.server.lab
            if self.path=='/api/control/create': data=self.server.control.create(cfg)
            elif self.path=='/api/control/start': data={'step_id':self.server.control.start(cfg['id'],cfg['tool'],cfg['config'])}
            elif self.path=='/api/control/cancel': self.server.control.cancel(); data={'requested':True}
            elif self.path=='/api/demo': data={'id':demo(lab.root).name}
            elif self.path=='/api/start':
                data={'run_id':self.server.control.direct_lab(cfg)}
            elif self.path=='/api/cancel': lab.cancel(); data={'requested':True}
            else: return self.reply({'error':'Not found'},404)
            self.reply(data)
        except Exception as ex: self.reply({'error':str(ex)},400)
if __name__=='__main__':
    server=ThreadingHTTPServer(('127.0.0.1',8526),Handler); server.lab=Lab(BIO/'v100'/'lab',BIO/'v097'); server.lab.legacy=BIO/'v099'; server.control=Control(BIO/'v100',BIO,Path(os.getenv('ARLAB_MD_ROOT',str(DATA/'arlab_v08'))),server.lab); print('ARLab v1 control :8526',flush=True); server.serve_forever()
