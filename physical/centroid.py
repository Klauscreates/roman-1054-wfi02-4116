from recover import *
from scipy.optimize import least_squares
def peak(im,p,c,w,sig):
    # Local maximum tested independently of the fit. Free positive Gaussian, variable width, quadratic background.
    u,v=np.rint(p).astype(int);y,x=np.mgrid[-5:6,-5:6];tile=im[v-5:v+6,u-5:u+6]
    x=x+u-p[0];y=y+v-p[1]
    r=np.hypot(x,y);prim=np.hypot(x+p[0]-c[0],y+p[1]-c[1])
    ok=(r<3.65)&(prim>3.9)
    pts=(maximum_filter(tile,3)==tile)&(r<1.5)
    nearest=r[pts].min()*.34 if pts.any() else 99.
    if ok.sum()<23:return {}
    raw=tile[ok];x=x[ok];y=y[ok]
    plane=np.column_stack([np.ones(len(x)),x,y,x*x,x*y,y*y])
    core=np.hypot(x,y)<1.35
    if not core.any():return {}
    unit=max(100,np.percentile(raw,85)-np.percentile(raw,10))
    q=(raw-np.median(raw))/unit
    init=np.linalg.lstsq(plane[~core],q[~core],rcond=None)[0]
    def cost(b):
        a1,x0,y0,k=b[:4]
        return a1*np.exp(-.5*((x-x0)**2+(y-y0)**2)/k**2)+plane@b[4:]-q
    start=[max(.2,min(8,max(q[core]-(plane@init)[core]))),0.,0.,sig,*init]
    sol=least_squares(cost,start,bounds=([0,-1.6,-1.6,.35]+[-np.inf]*6,[15,1.6,1.6,2.]+[np.inf]*6),loss='soft_l1',f_scale=.11,max_nfev=200)
    amp,dx,dy,s=sol.x[:4]
    east,north=w.pixel_scale_matrix@np.array([dx,dy])*3600
    return dict(east=east,north=north,miss=np.hypot(east,north),peak_px_sigma=s,expected_px_sigma=sig,local_peak_as=nearest if nearest<90 else '',fit_contrast=amp/max(width(sol.fun),1e-8),compact=bool(sol.success and .62*sig<s<1.55*sig and nearest<.25 and np.hypot(east,north)<.25))
def run():
    cat=catalog();tab=[];hold=[s['obs_id'] for s in read(P/'heldout.json')['images'].values()]
    hist={(r['file'],r['hypothesis']):r for r in rows(P/'recovery.csv')}
    for p in sorted(P.glob('ADP*.fits')):
        r,im,c,fix,co,w=get(p,cat)
        if r['band']!='Ks':continue
        for key,pt,other in [('fixed',fix,co),('comoving',co,fix)]:
            q=hist[(p.name,key)]
            k=max(float(r['seeing_px'])/2.355,.62)
            fit=peak(im,pt,c,w,k)
            high=float(q['net_mJy'])>float(q['p95_mJy'])
            keep=high and fit.get('compact',False)
            controls=[]
            for deg in range(20,350,10):
                x,y=pt-c;ang=np.deg2rad(deg);u=c+[x*np.cos(ang)-y*np.sin(ang),y*np.cos(ang)+x*np.sin(ang)]
                if contrast(im,u,k)/float(q['scale'])>float(q['p95_mJy'])+float(q['ann_med']):controls.append(peak(im,u,c,w,k).get('compact',False))
            result=dict(**q,phase='holdout' if r['obs_id'] in hold else 'initial',**fit,high=high,spatial_pass=keep,control_pass=sum(controls),resolution=r['resolution'],r68=r['r68_arcsec'])
            if fit:
                loc=pt+[0,0]+np.linalg.solve(w.pixel_scale_matrix,np.array([fit['east'],fit['north']])/3600)
                result.update(distance_to_other=np.linalg.norm(w.pixel_scale_matrix@(loc-other))*3600)
            tab.append(result)
    tab.sort(key=lambda r:float(r['mjd']))
    output('centroids.csv',tab)
    for r in tab:
        if r['hypothesis']=='fixed':print(r['date'],r['phase'][:1],*(round(float(r.get(k,99) or 99),3) for k in ('net_mJy','p95_mJy','east','north','miss','local_peak_as','peak_px_sigma','fit_contrast')),r['spatial_pass'])
if __name__=='__main__':run()
