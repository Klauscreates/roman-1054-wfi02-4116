"""Retry only the unanswered public catalogs. Check service responses before accepting any empty table."""
from basics import *
from astropy.io.votable import parse_single_table
from astropy.table import Table
from astropy.io import ascii

def query(name,spec):
    url,params,post=spec
    log=dict(url=url,params=params,utc=utc(),post=post,icrs=[a,d])
    try:
        if post:
            payload=f'target,ra1,dec1\n4116,{a},{d}\n'
            r=requests.post(url,data=params,files={'cat1':('pos.csv',payload,'text/csv')},timeout=(20,130))
        else:r=requests.get(url,params=params,timeout=(20,175))
        log.update(http=r.status_code,head=r.text[:600])
        r.raise_for_status()
        if 'VOTABLE' in r.text[:1000]:
            st=[v for v in ET.fromstring(r.content).iter() if v.attrib.get('name')=='QUERY_STATUS']
            if any(v.attrib.get('value')!='OK' for v in st):raise ValueError(str([v.text for v in st])[:400])
            table=parse_single_table(io.BytesIO(r.content)).to_table()
        else:
            table=ascii.read(r.text,format='csv')
        names={x.lower():x for x in table.colnames}
        ra,dec=next((names[x],names[y]) for x,y in [('ra','dec'),('raj2000','dej2000'),('_raj2000','_dej2000')] if x in names and y in names)
        sep=dist(np.asarray(table[ra],float),np.asarray(table[dec],float))
        log.update(count=len(table),closest=float(np.min(sep)) if len(sep) else None)
        table['sep_as']=sep
        table.sort('sep_as')
        table.write(B/(name+'.csv'),format='ascii.csv',overwrite=True)
        log.update(sha256=sha(B/(name+'.csv')))
    except Exception as e:log['error']=repr(e)[:450]
    dump(name+'.log',log);print(name,log.get('count'),log.get('closest'),log.get('error','')[:145],flush=True)
if __name__=='__main__':
    q={}
    for lab,tab in [('gps','ukidss_dr11plus.gpssource'),('decaps','decaps_dr2.object')]:
        sql=f'SELECT * FROM {tab} WHERE q3c_radial_query(ra,dec,{a:.9f},{d:.9f},0.003) LIMIT 500'
        q['retry_'+lab]=('https://datalab.noirlab.edu/query/query',dict(sql=sql,ofmt='csv',**{'async':'False','out':'','timeout':145}),False)
        adql=f"SELECT TOP 500 * FROM {tab} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a:.8f},{d:.8f},0.003))"
        q['vt_'+lab]=('https://datalab.noirlab.edu/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',QUERY=adql,FORMAT='votable'),False)
    q['cdsx_gps']=('https://cdsxmatch.u-strasbg.fr/xmatch/api/v1/sync',dict(request='xmatch',distMaxArcsec=15,selection='all',RESPONSEFORMAT='csv',colRA1='ra1',colDec1='dec1',cat2='vizier:II/316/gps6'),True)
    q['cdsx_ctrl']=(q['cdsx_gps'][0],dict(q['cdsx_gps'][1],cat2='vizier:I/355/gaiadr3'),True)
    with concurrent.futures.ThreadPoolExecutor(4) as pool:list(pool.map(lambda k:query(k,q[k]),list(reversed(q))))

