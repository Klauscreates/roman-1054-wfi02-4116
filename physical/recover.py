"""Use VIRAC2 field stars to calibrate a high-pass PSF statistic in the VVV Ks images."""
from archive import *
from scipy.ndimage import map_coordinates
from phot import width
def contrast(im,pos,sigma):
    # Fit a Gaussian core with quadratic local sky. Return coefficient in image units.
    u,v=np.rint(pos).astype(int)
    y,x=np.mgrid[-4:5,-4:5];x=x+u-pos[0];y=y+v-pos[1];sel=x*x+y*y<3.4**2
    z=im[v-4:v+5,u-4:u+5]
    if z.shape!=(9,9) or not np.all(np.isfinite(z[sel])):return np.nan
    x=x[sel];y=y[sel]
    design=np.column_stack([np.exp(-.5*(x*x+y*y)/sigma**2),np.ones(len(x)),x,y,x*y,x*x,y*y])
    return (np.linalg.pinv(design)@z[sel])[0]
def measure(im,c,fix,co,w,r,fl):
    rows0=rows(P/'virac.csv')
    aa,dd,pmx,pmy,ep,ms,du,uwe,nd,na=np.array([[float(v[k]) for k in ['ra','de','pmra','pmde','ref_epoch','phot_ks_mean_mag','duplicate','uwe','ks_n_det','ks_n_amb']] for v in rows0]).T
    dt=(Time(r['date']).jyear-ep)/3600000
    loc=np.column_stack(w.world_to_pixel_values(aa+pmx*dt/cos,dd+pmy*dt))+[r['reg_x'],r['reg_y']]
    mask=(du==0)&(uwe<1.5)&(nd>25)&(na<nd*.3)&(ms>11.8)&(ms<14.4)&(abs(loc-137).max(axis=1)<119)&(np.linalg.norm(loc-c,axis=1)>28)
    sig=max(float(r['seeing_px'])/2.355,.62)
    # Use the mean Ks magnitude (Vega converted to AB with the VISTA +1.84 offset).
    flux=3631*1000*10**(-.4*(ms+1.84))
    ids=np.where(mask)[0]
    vals=np.array([contrast(im,loc[j],sig)/flux[j] for j in ids])
    ok=(vals>0)&(abs(vals-np.median(vals))<2.75*width(vals))
    scale=np.median(vals[ok]);scatter=width(vals[ok])/scale
    ss=[dict(file=r['file'],virac2=rows0[j]['sourceid'],x=loc[j,0],y=loc[j,1],mJy=flux[j],response=val,used=keep) for j,val,keep in zip(ids,vals,ok)]
    assert scale>0 and ok.sum()>=10
    # Real star patches, normalized by catalog flux. Subtract the local median. Randomness is not needed.
    sel=np.where(ok&(abs(vals/scale-1)<.2))[0]
    sel=sel[np.argsort(abs(ms[ids[sel]]-13.3))][:24]
    ans=[];details=[]
    for typ,pos in [('fixed',fix),('comoving',co)]:
        vec=pos-c;theta=np.deg2rad(np.arange(20,350,10))
        trial=c+np.column_stack((vec[0]*np.cos(theta)-vec[1]*np.sin(theta),vec[0]*np.sin(theta)+vec[1]*np.cos(theta)))
        observed=contrast(im,pos,sig)/scale
        ann=np.array([contrast(im,pt,sig)/scale for pt in trial])
        zero=np.median(ann);err=width(ann)
        high=np.percentile(ann,95)
        # Fit each planted star at the actual test position and at all comparison positions.
        # Paste on a small patch to leave the FITS array unchanged.
        def inject(pt,j):
            u,v=np.rint(pt).astype(int);tile=im[v-5:v+6,u-5:u+6].copy()
            y,x=np.mgrid[-5:6,-5:6];rx=x+u-pt[0]+loc[j,0];ry=y+v-pt[1]+loc[j,1]
            src=map_coordinates(im,[ry,rx],order=1)
            src-=np.median(src[np.hypot(x,y)>4])
            tile+=src*fl/flux[j]
            return contrast(tile,pt-[u-5,v-5],sig)/scale
        inject_here=np.array([inject(pos,ids[k]) for k in sel])
        blind=np.array([inject(pt,ids[sel[k%len(sel)]]) for k,pt in enumerate(trial)])
        ans.append(dict(file=r['file'],date=r['date'],mjd=fits.getheader(P/r['file'],1)['MJD-OBS'],hypothesis=typ,n_cal=int(ok.sum()),scale=scale,scale_scatter=scatter,meas_mJy=observed,ann_med=zero,net_mJy=observed-zero,ann_mad_sigma=err,p95_mJy=high-zero,inject_mJy=fl,n_injected=len(sel),median_gain_mJy=np.median(inject_here)-observed,local_over95=int((inject_here>high).sum()),ring_over95=int((blind>high).sum()),ring_n=len(ann),null_ratio=(observed-zero)/err))
        for theta0,b,inj in zip(theta,ann,blind):details.append(dict(file=r['file'],hypothesis=typ,angle_deg=np.rad2deg(theta0),blank_mJy=b,after_mJy=inj,threshold_mJy=high))
    return ans,details,ss
if __name__=='__main__':
    f213=next(float(r['uJy'])/1000 for r in rows(P/'photometry.csv') if r['band']=='F213')
    res=[];samples=[];cal=[];cat=catalog()
    for p in sorted(P.glob('ADP*.fits')):
        r,im,c,fix,co,w=get(p,cat)
        if r['band']!='Ks':continue
        q,controls,cs=measure(im,c,fix,co,w,r,f213)
        res+=q;samples+=controls;cal+=cs
        print(r['date'],[(s['hypothesis'],s['n_cal'],round(s['scale_scatter'],2),round(s['net_mJy'],2),round(s['ann_mad_sigma'],2),round(s['median_gain_mJy'],2),s['local_over95'],s['ring_over95']) for s in q])
    output('recovery.csv',res);output('injections.csv',samples);output('ks_calibration.csv',cal)

