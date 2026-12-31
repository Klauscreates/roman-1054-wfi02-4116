"""Preselect new nights by seeing and observation time alone. One Ks product per UTC date."""
from images_check import cut
from basics import *
from astropy.time import Time
def choose():
    old={r['date'] for r in rows(P/'centroids.csv')}
    old.update(Time(float(r['mjdobs']),format='mjd').isot[:10] for r in rows(B/'obs_keys.csv') if r['catid'] in ('72373','58340','72517'))
    j={}
    for r in rows(P/'eso.csv'):
        if r['instrument_name']!='VIRCAM' or float(r['em_min'])<1.9e-6 or not r['s_resolution'] or float(r['s_resolution'])>.7:continue
        dt=Time(float(r['t_min']),format='mjd').isot[:10]
        if dt in old:continue
        if dt not in j or float(r['s_resolution'])<float(j[dt]['s_resolution']):j[dt]=dict(r,date=dt)
    return sorted(j.values(),key=lambda x:x['date'])
if __name__=='__main__':
    jobs=choose()
    print(len(jobs),flush=True)
    save('new_dates.csv',jobs)
    dump('wider_plan.json',dict(exclusion='Previously tested nights plus the three ambiguous Ks measurements',decision='Each remaining UTC date, best VIRCAM Ks resolution <=0.70 arcsec. Ignore all position information in image selection.',search='Find local maxima throughout 1.5 arcsec around #4116. Track all, removing the central 1.3 arcsec around HD 162720 for the secondary peak check. Compare recurrent peaks to same-radius rotated controls and count how often the Roman direction has a peak within 0.25 arcsec. Count at most once per night. Do not interpret as a parallax or a complete search for any moving star.',utc=utc()))
    with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(cut,jobs))

