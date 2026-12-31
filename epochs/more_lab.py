from anonymous import *
def get(n,query):
 log=dict(utc=utc(),query=query,url='https://datalab.noirlab.edu/query/query')
 try:
    r=requests.get(log['url'],params={'sql':query,'ofmt':'csv','out':'','async':'False','drop':'False'},headers={'X-DL-AuthToken':ANON_TOKEN,'X-DL-TimeoutRequest':'135'},timeout=(20,170))
    log.update(status=r.status_code,head=r.text[:260])
    r.raise_for_status()
    assert ',' in r.text.splitlines()[0]
    (B/(n+'.csv')).write_bytes(r.content)
    log.update(sha256=sha(B/(n+'.csv')),rows=len(rows(B/(n+'.csv'))))
 except Exception as e:log['error']=str(e)[:230]
 dump(n+'.log',log);print(n,log.get('rows'),log.get('head','')[:120],log.get('error','')[:120],flush=True)
if __name__=='__main__':
 q={'catalog_schema':"SELECT table_schema,table_name FROM information_schema.tables WHERE table_schema IN ('decaps_dr2','ukidss_dr11plus') ORDER BY table_name LIMIT 500"}
 for n,t,k in [('gps','ukidss_dr11plus.gpssource','epoch'),('decaps','decaps_dr2.object','epochmean')]:
    q['refs_'+n]=f'SELECT ra,dec,{k} FROM {t} WHERE q3c_radial_query(ra,dec,{a},{d},0.011) LIMIT 4000'
 with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(lambda k:get(k,q[k]),q))
