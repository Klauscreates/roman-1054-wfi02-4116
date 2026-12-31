"""Raw maxima on new dates, without seeded Gaussian fitting. Keep every neighboring peak and the control counts."""
from basics import *
from motion import zero
from archive import get,catalog,maximum_filter,fits
from scipy.spatial import cKDTree
from astropy.time import Time
def maxima(im,origin,w):
    y,x=np.where((maximum_filter(im,3)==im)&np.isfinite(im))
    keep=np.hypot(x-origin[0],y-origin[1])<24
    x,y=x[keep],y[keep]
    def refine(u,v,r):
        return np.clip(.5*(u-r)/(u-2*v+r+1e-9),-.5,.5)
    dx=refine(im[y,x-1],im[y,x],im[y,x+1])
    dy=refine(im[y-1,x],im[y,x],im[y+1,x])
    pix=np.column_stack([x,y]);fitted=pix+np.column_stack([dx,dy])
    return (pix-origin)@w.pixel_scale_matrix.T*3600,(fitted-origin)@w.pixel_scale_matrix.T*3600
def run():
    cat=catalog();out=[];peaks=[];controls=[];angles=np.arange(20,350,10)
    grid=np.arange(-100,101,2)
    X,Y=np.meshgrid(grid,grid)
    mu=np.column_stack((X.ravel(),Y.ravel()))
    count=np.zeros(len(mu),int)
    for job in rows(B/'new_dates.csv'):
        key='img_'+job['access_url'].split('?')[-1].replace(':','-')+'.fits'
        p=B/key
        if not p.exists():print('missing',key);continue
        r,im,c,fix,co,w=get(p,cat)
        assert r['date']==job['date']
        meta=dict(date=r['date'],file=key,mjd=float(job['t_min']),resolution=r['resolution'],nreg=r['matches'],reg68=r['r68_arcsec'])
        raw,adj=maxima(im,fix,w)
        primary=w.pixel_scale_matrix@(c-fix)*3600;comoving=w.pixel_scale_matrix@(co-fix)*3600
        norm=lambda xy: np.linalg.norm(xy,axis=-1)
        valid=norm(raw-primary)>1.3
        raw,adj=raw[valid],adj[valid]
        rr=norm(raw)
        for j in np.argsort(rr):
            if rr[j]>1.5:break
            peaks.append(dict(**meta,raw_e=raw[j,0],raw_n=raw[j,1],raw_sep=rr[j],east=adj[j,0],north=adj[j,1],sep=norm(adj[j]),HD_sep=norm(adj[j]-primary)))
        i=np.argmin(rr)
        near=cKDTree(raw)
        dt=(meta['mjd']-zero.mjd)/365.25
        count+=(near.query(mu*dt/1000)[0]<=.25)
        u,v=-primary;cos=np.cos(np.deg2rad(angles));sin=np.sin(np.deg2rad(angles))
        ctrl=primary+np.column_stack([u*cos-v*sin,v*cos+u*sin])
        controls.append(near.query(ctrl)[0])
        out.append(dict(**meta,n15=int((rr<=1.5).sum()),closest=rr[i],east=adj[i,0],north=adj[i,1],fixed=rr[i]<=.25,co=near.query(comoving)[0]<=.25,co_sep=near.query(comoving)[0],ring_hits=int((controls[-1]<=.25).sum())))
    save('new_peaks.csv',peaks);save('new_test.csv',out)
    ctr=(np.array(controls)<=.25).sum(axis=0)
    save('controls.csv',[dict(deg=k,hits=v)for k,v in zip(angles,ctr)])
    np.savez_compressed(B/'tracks.npz',axis=grid,count=count.reshape(X.shape))
    close=[r for r in out if r['fixed']]
    summary=dict(requested=len(rows(B/'new_dates.csv')),dates=len(out),first=out[0]['date'],last=out[-1]['date'],fixed=len(close),co=sum(int(r['co']) for r in out),controls_median=np.median(ctr),controls_max=max(ctr),max_angle=angles[np.argmax(ctr)],control_hits=ctr.sum(),control_n=ctr.size*len(out),median_reg=np.median([r['reg68']for r in out]),min_refs=min(r['nreg']for r in out),max_reg=max(r['reg68'] for r in out),hits35=sum(int(r['closest']<=.35)for r in out),best=int(max(count)),maxima=mu[count==max(count)].tolist()[:12],best_50_80=int(max(count[(norm(mu)>=50)&(norm(mu)<=80)])),vector_units='mas/year, no parallax, 2 mas/yr grid in each direction. Count-only comparison at 0.25 arcsec. Control angles correlated.')
    if close:summary['median_refined_offset_arcsec']=np.median([np.hypot(r['east'],r['north'])for r in close])
    print(summary);dump('new_summary.json',summary)
if __name__=='__main__':run()
