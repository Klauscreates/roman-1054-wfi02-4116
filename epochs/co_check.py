from images_check import cut
from basics import *
for t in rows(B/'neighbors.csv'):
 if float(t['comoving_sep'])>=.25 or t['product'] not in ('tile','pawprint'):continue
 for r in rows(P/'eso.csv'):
    if r['instrument_name']=='VIRCAM' and abs(float(r['t_min'])-float(t['mjd']))<.00002:cut(r)
