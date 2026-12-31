from basics import *
from astropy.io import fits
soda='https://dataportal.eso.org/dataPortal/soda/sync'
def collect():
 recs={}
 def add(did,source,catname='',kind=''):
    k=did.split('?')[-1].replace(':','-')
    recs[k]=dict(key=k,archive_id=did,cutout=source,catname=catname,kind=kind)
 for p in sorted(B.glob('ADP*.xml')):
    f=P/(p.stem+'.fits')
    if not f.exists():continue
    m=read(f.with_suffix('.fits.log'))
    for t in links(p):
        if t[9]=='SCIENCE.SRCTBL':add(t[10].split('ID=',1)[1],f.name,t[8],'direct')
    for v in rows(B/'vistatables.csv'):
        if abs(float(v['t_min'])-float(m['t_min']))<.00001 and v['obs_collection']==m['obs_collection'] and abs(float(v['em_min'])-float(m['em_min']))<.00000006:
            did=v['obs_publisher_did'];key=did.split('?')[-1].replace(':','-')
            if key not in recs and '2024-09' not in key and '2024-11' not in key:add(did,f.name,'','time')
 for v in rows(B/'vistatables.csv'):
    if v['obs_collection']=='MW-BULGE-PSFPHOT' or 'ADP.2024-06-03' in v['obs_publisher_did']:
        add(v['obs_publisher_did'],'','','supplement')
 return list(recs.values())
def get(r):
 n='tbl_'+r['key']+'.fits'
 if (B/n).exists():return
 par=dict(ID=r['archive_id'],CIRCLE=f"{a} {d} 0.011")
 log=dict(url=soda,params=par,utc=utc())
 try:
    with requests.get(soda,params=par,timeout=(15,110),stream=True) as x:
        log.update(status=x.status_code,actual=x.url)
        if x.ok and int(x.headers.get('Content-Length',0))<25000000:
            b=bytearray()
            for block in x.iter_content(32768):
                b.extend(block)
                if len(b)>25000000:raise ValueError('response exceeds cutout size')
            if b.startswith(b'SIMPLE'):
                with fits.open(io.BytesIO(b)) as h:
                    counts=[t.header.get('NAXIS2',-1) for t in h];log['counts']=counts
                (B/n).write_bytes(b);log['sha256']=sha(B/n);print(n,len(b),counts,flush=True)
            else:log.update(error=str(b[:500]))
        else:log.update(error=str(next(x.iter_content(500),b''))[:480])
 except Exception as e:log.update(error=str(e)[:320])
 if 'error' in log:print(n,log['error'][:80],flush=True)
 dump(n+'.log',log)
if __name__=='__main__':
 jobs=collect();save('table_index.csv',jobs)
 print(len(jobs),flush=True)
 with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(get,jobs))

