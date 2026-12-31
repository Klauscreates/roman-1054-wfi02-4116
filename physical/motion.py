from lib import *
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import warnings
warnings.filterwarnings('ignore',message='ERFA function.*dubious year.*')
ra,de,pmx,pmy,px=[float(primary[k]) for k in ['RA_ICRS','DE_ICRS','pmRA','pmDE','Plx']]
ra0,de0=np.deg2rad([ra,de]);cos=np.cos(de0)
E=np.array([-np.sin(ra0),np.cos(ra0),0]);N=np.array([-np.cos(ra0)*np.sin(de0),-np.sin(ra0)*np.sin(de0),cos])
pm=np.array([pmx,pmy])/1e3
def prop(t):
    vec=get_body_barycentric('earth',t).xyz.to_value('AU')
    return pm*(t.tcb.jyear-2016)-px/1000*np.array([E@vec,N@vec])
def sky(x):return np.array([ra,de])+x/[3600*cos,3600]
zero=Time(cfg['t0_utc']);from16=prop(zero)
v0=np.array([(a-ra)*3600*cos,(d-de)*3600])-from16
def calc(t):
    v=prop(t);dc=v-from16;s=v0-dc
    return dict(utc=t.utc.isot,mjd=t.utc.mjd,primary_ra=sky(v)[0],primary_dec=sky(v)[1],
        fixed_ra=a,fixed_dec=d,comoving_ra=sky(v+v0)[0],comoving_dec=sky(v+v0)[1],
        fixed_east_as=s[0],fixed_north_as=s[1],fixed_sep_as=np.linalg.norm(s),fixed_PA_deg=np.rad2deg(np.arctan2(*s))%360,
        comoving_east_as=v0[0],comoving_north_as=v0[1],comoving_sep_as=np.linalg.norm(v0),comoving_PA_deg=np.rad2deg(np.arctan2(*v0))%360,
        hypotheses_gap_as=np.linalg.norm(dc),fixed_minus_comoving_east_as=-dc[0],fixed_minus_comoving_north_as=-dc[1])
if __name__=='__main__':
    dates=[Time(str(y)+cfg['t0_utc'][4:]) for y in range(1998,2032)]+[Time(r['utc']) for r in obs[1:]]
    dates+= [Time(float(read(p)['t_min']),format='mjd') for p in P.glob('*.fits.log') if 't_min' in read(p)]
    data=[calc(t) for t in sorted(dates,key=lambda t:t.mjd)]
    output('motion.csv',data)
    for r in data:
        if r['utc'][:4] in ['2001','2010','2016','2026','2027','2028'] and (r['utc'][5:10]=='09-15' or r['utc'][:10]=='2026-10-12'):print(r['utc'],*(round(r[k],5) for k in ['fixed_sep_as','fixed_PA_deg','hypotheses_gap_as','fixed_minus_comoving_east_as','fixed_minus_comoving_north_as']))

