from pathlib import Path
import sys,os,math,csv,io,hashlib,json,re,requests,numpy as np,datetime,concurrent.futures,xml.etree.ElementTree as ET
B=Path(__file__).resolve().parent
P=B.parent/'physical'
sys.path.insert(0,str(P))
from lib import read,sha,rows,a,d,cfg,primary
cd=math.cos(math.radians(d))
def dump(n,x):(B/n).write_text(json.dumps(x,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else str(v),allow_nan=False),encoding='utf8')
def save(n,x):
 with (B/n).open('w',encoding='utf8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in x for k in r)));w.writeheader();w.writerows(x)
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def tap(url,q):return (url,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
def fetch(n,url,p):
 dst=B/n
 if dst.exists():return
 log=dict(url=url,params=p,utc=utc())
 try:
    r=requests.get(url,params=p,timeout=(15,90))
    log.update(status=r.status_code,actual=r.url)
    if r.ok and not re.search(rb'QUERY_STATUS.{0,15}ERROR|<!doctype html|<html',r.content[:1500],re.I):
        dst.write_bytes(r.content);log.update(bytes=len(r.content),sha256=sha(dst));print(n,len(r.content),r.content[:72],flush=True)
    else:log.update(error=r.text[:1000]);print(n,r.status_code,r.text[:80],flush=True)
 except Exception as e:log.update(error=str(e)[:500]);print(n,str(e)[:90],flush=True)
 dump(n+'.log',log)
def many(q,workers=4):
 with concurrent.futures.ThreadPoolExecutor(workers) as pool:list(pool.map(lambda n:fetch(n,*q[n]),q))
def dist(ra,de):return np.hypot((ra-a)*cd,de-d)*3600
def links(p):
 return [[x.text or '' for x in row] for row in ET.parse(p).findall('.//{*}TR')]

