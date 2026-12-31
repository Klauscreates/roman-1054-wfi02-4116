from retry import query
from basics import *
q={}
for n in ('VVV_MPHOT_Ks_V2','VVV_VAR_V2'):
 ids=','.join(t['sourceid'] for t in rows(B/'VVV_CAT_V2.csv'))
 q[n+'.csv']=tap('https://archive.eso.org/tap_cat/sync',f'select top 6000 * from safcat.{n} where SOURCEID in ({ids})')
with concurrent.futures.ThreadPoolExecutor(3) as pool:
 tasks=[pool.submit(query,'xmatch_'+key,('https://cdsxmatch.cds.unistra.fr/xmatch/api/v1/sync',dict(request='xmatch',distMaxArcsec=15,selection='all',RESPONSEFORMAT='csv',colRA1='ra1',colDec1='dec1',cat2='vizier:'+tab),True)) for key,tab in [('gps','II/316/gps6'),('control','I/355/gaiadr3')]]
 many(q,2)
 for u in tasks:u.result()

