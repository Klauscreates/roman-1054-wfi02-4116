"""NOIRLab public synchronous query interface, using astro-datalab's built-in anonymous access. No account or local credentials."""
from basics import *
sys.path.insert(0,str(B/'public_client'))
from dl.Util import ANON_TOKEN
def check(name,tab):
 q=f"SELECT * FROM {tab} WHERE q3c_radial_query(ra,dec,{a:.10f},{d:.10f},0.003) LIMIT 500"
 log=dict(utc=utc(),query=q,url='https://datalab.noirlab.edu/query/query')
 try:
    r=requests.get(log['url'],params={'sql':q,'ofmt':'csv','out':'','async':'False','drop':'False'},headers={'X-DL-AuthToken':ANON_TOKEN,'X-DL-TimeoutRequest':'135'},timeout=(20,170))
    log.update(status=r.status_code,head=r.text[:320])
    r.raise_for_status()
    rr=csv.DictReader(io.StringIO(r.text))
    assert 'ra' in rr.fieldnames and 'dec' in rr.fieldnames, 'No RA and Dec returned'
    rec=[dict(s,separation_arcsec=dist(float(s['ra']),float(s['dec']))) for s in rr]
    log['row_count']=len(rec)
    (B/(name+'_original.csv')).write_bytes(r.content)
    if rec:
        rec.sort(key=lambda s:s['separation_arcsec'])
        log['nearest']=rec[0]['separation_arcsec'];save(name+'_sorted.csv',rec)
 except Exception as e:log['error']=str(e)[:250]
 dump(name+'.log',log);print(name,log.get('row_count'),log.get('nearest'),log.get('head','')[:100],log.get('error','')[:130],flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(2) as pool:
    tasks=[pool.submit(check,l,t)for l,t in [('public_gps','ukidss_dr11plus.gpssource'),('public_decaps','decaps_dr2.object')]]
    for u in tasks:u.result()
