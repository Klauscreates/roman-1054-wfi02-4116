"""Counterpart tests at both sky positions. Absolute offsets for the two external catalogs are primary."""
from basics import *
from analyze import project,register
from motion import zero,calc,Time,E,N,get_body_barycentric
from collections import Counter
def catalogs():
    out=[];info={}
    for label,col,fmt,idcol in [('decaps','epochmean','mjd','obj_id'),('gps','epoch','jyear','sourceid')]:
        rr=rows(B/f'public_{label}_sorted.csv')
        larger=B/f'refs_{label}.csv'
        ref=rows(larger) if larger.exists() else rr
        mid=Time(np.median([float(r[col]) for r in ref]),format=fmt)
        xy=project([s['ra']for s in ref],[s['dec']for s in ref])
        sh,n,scatter=register(xy,mid)
        ready=n>=15
        ss=[]
        for r in rr:
            t=Time(float(r[col]),format=fmt)
            v=calc(t)
            o=project([r['ra']],[r['dec']])[0]
            delta=np.array([v['fixed_minus_comoving_east_as'],v['fixed_minus_comoving_north_as']])
            z=dict(catalog=label,id=r[idcol],mean_year=t.jyear,ra=r['ra'],dec=r['dec'],east=o[0],north=o[1],sep=float(r['separation_arcsec']),co=np.linalg.norm(o+delta),reg_sep=np.linalg.norm(o-sh) if ready else '',reg_co=np.linalg.norm(o-sh+delta)if ready else '',to_primary=np.linalg.norm(o+[v['fixed_east_as'],v['fixed_north_as']]),**{key:r[key]for key in ['ndet','ndet_ok','nmag_g','nmag_r','nmag_i','nmag_z','nmag_y','mergedclass','k_1pperrbits','k_2pperrbits','jppErrBits'.lower(),'hpperrbits'] if key in r})
            ss.append(z)
        out.extend(ss)
        info[label]=dict(rows=len(rr),ref_total=len(ref),matched=n,ref_year=mid.jyear,offset=sh.tolist(),scatter=scatter,nearest=ss[0],closest_comoving=min(ss,key=lambda s:s['co']),closest_reg=min(s['reg_sep']for s in ss),closest_reg_co=min(s['reg_co']for s in ss))
        if label=='decaps':
            info[label].update(closest_ok=min(s['sep']for s in ss if int(s['ndet_ok'])>0),closest_ok_position=min(dist(float(r['ra_ok']),float(r['dec_ok']))for r in rr if int(r['ndet_ok'])>0))
    save('external_matches.csv',out);dump('external_summary.json',info)
    for name,v in info.items():print(name,v['matched'],v['offset'],v['scatter'],v['closest_reg'],v['closest_comoving']['id'],v['closest_comoving']['co'],v['closest_reg_co'],v.get('closest_ok'))
def trajectories(unmasked=False):
    # Include trial annual parallax terms at each distance. Raw peak locations within 1.5" are sufficient for tracks <=80 mas/yr over these dates.
    records=rows(B/'new_test.csv');peaks=rows(B/('unmasked.csv' if unmasked else 'new_peaks.csv'))
    xy=np.array([[float(r['raw_e']),float(r['raw_n'])]for r in peaks])
    dates=[r['date']for r in records]
    t=Time([float(r['mjd'])for r in peaks],format='mjd')
    dt=(t.utc.mjd-zero.utc.mjd)/365.25
    rel=get_body_barycentric('earth',t).xyz.to_value('AU')-get_body_barycentric('earth',zero).xyz.to_value('AU')[:,None]
    dirs=np.deg2rad(np.arange(360));units=np.array([np.cos(dirs),np.sin(dirs)]).T
    groups=[[i for i,p in enumerate(peaks) if p['date']==day] for day in dates]
    rings=[];mask=np.array([r['date']for r in peaks])
    for dist_pc in [100,8000]:
        par=-np.array([E@rel,N@rel]).T/dist_pc
        for vt in [0,1.5,3,5,8,10,15,20,25,30,35,50,100,150,200]:
            mu=vt/(4.74047*dist_pc)
            if np.max(abs(dt))*mu+np.max(np.linalg.norm(par,axis=1))+.25>1.5:continue
            sep=np.linalg.norm((xy-par)[:,None,:]-dt[:,None,None]*mu*units[None,:,:],axis=2)
            counts=np.sum([np.any(sep[g,:]<=.25,axis=0)for g in groups if g],axis=0)
            rings.append(dict(pc=dist_pc,transverse_kms=vt,mu_masyr=1000*mu,min_hits=counts.min(),median_hits=np.median(counts),max_hits=counts.max(),nights=len(records)))
    save('unmasked_tracks.csv' if unmasked else 'trajectories.csv',rings);print([(u['pc'],u['transverse_kms'],int(u['max_hits'])) for u in rings])
if __name__=='__main__':catalogs();trajectories();trajectories(True)
