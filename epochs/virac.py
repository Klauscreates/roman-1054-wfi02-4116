from basics import *
url='https://archive.eso.org/tap_cat/sync'
q={}
for base in ['','REJECTED_']:
    k='reject' if base else 'main'
    for suffix in ['SOURCES','LC']:
        name='safcat.VVVX_VIRAC_V2_'+base+suffix
        rad=.00145 if suffix=='SOURCES' else .00033
        qry=f"select top 15000 * from {name} where 1=contains(point('ICRS',ra,de),circle('ICRS',{a},{d},{rad}))"
        q[k+suffix+'.csv']=tap(url,qry)
for name in ['VVV_CAT_V2','VVV_bandMergedSourceCat_V3']:
 q[name+'.csv']=tap(url,f"select top 200 IAUNAME,sourceid,ra2000,dec2000 from safcat.{name} where 1=contains(point('ICRS',ra2000,dec2000),circle('ICRS',{a},{d},.002))")
s0=rows(P.parent.parent/'roman1054_stamps/finder/virac_rejected.txt')
s1=rows(P/'virac.csv')
for tag,ls in [('rejected_',s0),('',s1)]:
 ids=','.join(r['sourceid'] for r in ls if dist(float(r['ra']),float(r['de']))<=3.6)
 if ids:q[tag+'by_id.csv']=tap(url,f"select top 15000 * from safcat.VVVX_VIRAC_V2_{tag.upper()}LC where sourceid in ({ids})")
for u in q.values():u[1]['MAXREC']=15000
if __name__=='__main__':many(q,3)

