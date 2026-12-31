from pathlib import Path
import sys, json,csv,numpy as np,hashlib
P=Path(__file__).resolve().parent
H=P.parent;S=H.parent/'roman1054_stamps'
sys.path.insert(0,str(H))
def read(p):return json.loads(p.read_text(encoding='utf8'))
def dump(n,obj):(P/n).write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf8')
def rows(p):return list(csv.DictReader(p.open(encoding='utf8')))
def output(n,data):
 with (P/n).open('w',newline='',encoding='utf8') as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in data for k in r)));w.writeheader();w.writerows(data)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
cfg=read(P/'target.json')
a,d=cfg['icrs_deg']
obs=read(H/'provenance.json')
if (P/'blue.json').exists():obs.append(read(P/'blue.json'))
def stamp(i):return (H if i<10 else P)/f'stamp{i}.npz'
primary=rows(H/'primary.csv')[0]
assert primary['Source']==cfg['primary_dr3']
def paths(i):
 r=obs[i];ds=r['dataset']
 if i==10:return P/'blue'/r['raw_sample']['file'],P/'blue/raw.npz'
 f=S/'stamps' if i<2 else (S/'followup' if i<6 else H/'extra')/ds
 rf=S/'ramps' if i<2 else f/'raw'
 name=r['raw_sample']['file']
 return f/name,rf/name

