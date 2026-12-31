from virac import *
jobs={}
for kind,sel in [('REJECTED_','reject'),('','main')]:
 rr=rows(B/(sel+'SOURCES.csv'))
 for k in range(0,len(rr),30):
    ids=','.join(r['sourceid'] for r in rr[k:k+30])
    jobs[f'{sel}_lc_{k}.csv']=tap(url,f"select top 30000 * from safcat.VVVX_VIRAC_V2_{kind}LC where sourceid in ({ids})")
    jobs[f'{sel}_lc_{k}.csv'][1]['MAXREC']=30000
many(jobs,2)
ids={r['catid'] for p in B.glob('*_lc_*.csv') for r in rows(p) if dist(float(r['ra']),float(r['de']))<.75}
if ids:
 fetch('obs_keys.csv',*tap(url,f"select * from safcat.VVVX_VIRAC_V2_OBS where catid in ({','.join(sorted(ids))})"))

