from basics import *
from astropy.io import fits
def cut(r):
 k=r['access_url'].split('?')[-1].replace(':','-')
 n='img_'+k+'.fits'
 if (B/n).exists():return
 url='https://dataportal.eso.org/dataPortal/soda/sync'
 par=dict(ID='ivo://eso.org/ID?'+r['access_url'].split('?')[-1],CIRCLE=f'{a} {d} 0.013')
 log=dict(r,url=url,params=par,utc=utc())
 try:
    q=requests.get(url,params=par,timeout=(15,90))
    log.update(status=q.status_code)
    if q.ok and q.content.startswith(b'SIMPLE'):
        with fits.open(io.BytesIO(q.content)) as h:
            log.update(filename=h[0].header.get('ORIGFILE'),ext=h[1].name)
        (B/n).write_bytes(q.content);log['sha256']=sha(B/n)
        print(n,log['filename'],log['ext'],flush=True)
    else:log['error']=str(q.content[:120])
 except Exception as e:log.update(error=str(e)[:120])
 dump(n+'.log',log)
if __name__=='__main__':
 dates=[float(r['mjdobs']) for r in rows(B/'obs_keys.csv') if r['catid'] in ('72373','58340','72517')]
 dates+=[float(r['mjd']) for r in rows(B/'neighbors.csv') if r['registered_sep'] and float(r['registered_sep'])<.36]
 jobs=[r for r in rows(P/'eso.csv') if r['instrument_name']=='VIRCAM' and min(abs(float(r['t_min'])-t) for t in dates)<.000021]
 print('images',len(jobs),'times',dates)
 with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(cut,jobs))

