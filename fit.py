import numpy as np
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.optimize import least_squares
def fit(z,pt):
    x0,y0=pt
    u,v=round(x0),round(y0)
    a=z[v-6:v+7,u-6:u+7]
    if a.shape!=(13,13) or np.isfinite(a).sum()<80:raise RuntimeError('Insufficient patch')
    yy,xx=np.mgrid[-6:7,-6:7]
    xx=xx+u-x0;yy=yy+v-y0
    valid=np.isfinite(a)
    xx=xx[valid];yy=yy[valid];z=a[valid]
    # Normalized Gaussian with planar background. Sigma values are shape parameters.
    b=np.column_stack((np.ones_like(z),xx,yy))
    border=np.hypot(xx,yy)>4.5
    beta=np.linalg.lstsq(b[border],z[border],rcond=None)[0]
    dz=z-b@beta
    unit=max(np.percentile(abs(dz),90),60.)
    def resid(p):
        dx,dy,sx,sy,rho,amp=p[:6];x=(xx-dx)/sx;y=(yy-dy)/sy
        return amp*np.exp(-.5*(x*x+y*y-2*rho*x*y)/(1-rho*rho))+b@p[6:]-dz/unit
    near=np.hypot(xx,yy)<=2.2
    j=np.argmax(np.where(near,dz,-np.inf))
    sol=[]
    for start in [(0.,0.),(xx[j],yy[j])]:
        p0=[*start,.95,.95,0,np.clip(dz[j]/unit,.4,12),0,0,0]
        q=least_squares(resid,p0,bounds=([-3,-3,.35,.35,-.94,0,-20,-10,-10],[3,3,6,6,.94,60,20,10,10]),loss='soft_l1',f_scale=.35,max_nfev=130)
        sol.append(q)
    best=min(sol,key=lambda q:q.cost)
    dx,dy,sx,sy,rho,amp=best.x[:6]
    minor,major=np.sqrt(np.linalg.eigvalsh([[sx*sx,rho*sx*sy],[rho*sx*sy,sy*sy]]))
    resid_dn=best.fun*unit
    noise=max(1,1.4826*np.median(np.abs(resid_dn-np.median(resid_dn))))
    contrast=amp*unit/noise
    xy=(dx+x0,dy+y0)
    smooth=gaussian_filter(np.nan_to_num(a,nan=np.nanmedian(a)),.65)
    yy2,xx2=np.where(maximum_filter(smooth,5)==smooth)
    local=bool(np.min(np.hypot(xx2+u-6-xy[0],yy2+v-6-xy[1]))<=1.4)
    reasons=[]
    if not best.success:reasons.append('fit failed')
    if np.hypot(dx,dy)>2.5:reasons.append('off center')
    if not local:reasons.append('no local maximum')
    if minor<.40 or major>1.8:reasons.append('width')
    if major/minor>1.6:reasons.append('elongation')
    if contrast<5:reasons.append('low contrast')
    return dict(dx=float(dx),dy=float(dy),axis_ratio=float(major/minor),sigma_major=float(major),sigma_minor=float(minor),
        contrast=float(contrast),local_peak=local,valid_pixels=len(z),accepted=not reasons,reason=' | '.join(reasons) or 'passes')
