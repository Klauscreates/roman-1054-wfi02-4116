from basics import *
tapurl='https://datalab.noirlab.edu/tap/sync'
viz='https://vizier.idia.ac.za/viz-bin/asu-tsv'
q={'decaps.csv':tap(tapurl,f"select top 500 * from decaps_dr2.object where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a},{d},0.0083333333))"),
 'schema.csv':tap(tapurl,"select table_name from tap_schema.tables where schema_name='decaps_dr2'"),
 'eso_schema.csv':tap('https://archive.eso.org/tap_cat/sync',"select table_name from TAP_SCHEMA.tables where table_name like '%VVV%'"),
 'ukgps.tsv':(viz,{'-source':'II/316/gps6','-c':f'{a} {d}','-c.rs':300,'-out.add':'_r','-sort':'_r','-out.max':100}),
 'ukgps_alt.tsv':(viz,{'-source':'II/319/gps9','-c':f'{a} {d}','-c.rs':300,'-out.add':'_r','-sort':'_r','-out.max':100}),
 'vista_cols.csv':tap('https://archive.eso.org/tap_obs/sync',"select column_name from tap_schema.columns where table_name='ivoa.obscore'"),
 'vistatables.csv':tap('https://archive.eso.org/tap_obs/sync',f"select top 2000 obs_collection,obs_id,dataproduct_type,obs_publisher_did,instrument_name,t_min,em_min,access_url from ivoa.obscore where instrument_name='VIRCAM' and 1=contains(point('ICRS',{a},{d}),s_region) and dataproduct_type<>'image'")}
for index,p in enumerate([P/'eso_link2.xml',P/'eso_link.xml']):
    t=next(r for r in links(p) if r[9]=='SCIENCE.SRCTBL')
    q[f'cat{index}.xml']=(t[-1],{})
for p in P.glob('ADP*.fits.log'):
 r=read(p)
 q[p.name[:-9]+'.xml']=(r['access_url'],{})
if __name__=='__main__':many(q)

