"""Exploratory relative astrometry in early reads, unforced sector scan and chromatic null test."""
from common import *
from fit import fit
from scipy.ndimage import map_coordinates,gaussian_filter,maximum_filter
from scipy.optimize import minimize
piv=dict(F062=.6291,F087=.8696,F106=1.0567,F129=1.2901,F146=1.4378,F158=1.5749,F184=1.8394,F213=2.1230)
def radius(X,Y,c):return np.hypot(X-c[0],Y-c[1])
def symmetry(a,c,dc):
    Y,X=np.indices(a.shape);r=radius(X,Y,c)
    mask=np.isfinite(a)&(r>=7)&(r<=31)&(radius(X,Y,c+dc)>6)&(radius(X,Y,c-dc)>6)
    y,x=np.where(mask)
    def loss(v):
        b=map_coordinates(a,[2*v[1]-y,2*v[0]-x],order=1,cval=np.nan)
        return np.nanmedian(np.abs(a[y,x]-b))
    seeds=np.array([c+[i,j] for i in np.arange(-.8,.81,.2) for j in np.arange(-.8,.81,.2)])
    start=seeds[np.argmin([loss(v) for v in seeds])]
    best=minimize(loss,start,method='Nelder-Mead',bounds=[(v-1.25,v+1.25) for v in c],options=dict(initial_simplex=[start,start+[.05,0],start+[0,.05]],xatol=.001,maxiter=120))
    u,v=best.x
    return best.x,a-map_coordinates(a,[2*v-Y,2*u-X],order=1,cval=np.nan)
def pos(v):
    return dict(east=v[0],north=v[1],sep=np.linalg.norm(v),pa=np.rad2deg(np.arctan2(*v))%360)
def measure(im,pt,c,J):
    try:f=fit(im,pt)
    except RuntimeError:return dict(accepted=False,reason='masked')
    xy=pt+[f['dx'],f['dy']]
    return dict(**pos(J@(xy-c)),**f,x=xy[0],y=xy[1])
def aperture(a,p):
    y,x=np.indices(a.shape);r=radius(x,y,p);ok=np.isfinite(a)
    inn=(r<1.6)&ok;ann=(r>=3)&(r<5)&ok
    if inn.sum()<4 or ann.sum()<18:return np.nan
    return np.mean(a[inn])-np.median(a[ann])
def sector(a,c,J,v):
    # Locate the strongest positive compact peak without fixing the radial distance.
    y,x=np.indices(a.shape);e,n=np.einsum('ij,jkl->ikl',J,[x-c[0],y-c[1]])
    r=np.hypot(e,n);theta=np.arctan2(n*v[0]-e*v[1],n*v[1]+e*v[0])
    q=np.isfinite(a)
    def smooth(s):
        w=gaussian_filter(q.astype(float),s)
        return gaussian_filter(np.nan_to_num(a),s)/np.maximum(w,.001),w
    hi,w=smooth(.7);low,w2=smooth(2.2)
    u=hi-low
    take=q&(w>.95)&(w2>.72)&(r>.48)&(r<2.6)&(abs(theta)<np.deg2rad(20))&(u==maximum_filter(u,3))&(u>0)
    if not np.any(take):return {}
    j,i=np.unravel_index(np.argmax(np.where(take,u,-np.inf)),q.shape)
    return dict(sector_east=e[j,i],sector_north=n[j,i],sector_r=r[j,i],sector_from_anchor=np.linalg.norm([e[j,i]-v[0],n[j,i]-v[1]]),sector_score=u[j,i],sector_peaks=int(take.sum()))
def main():
    data=[];rows=[]
    for m in read(H/'images.json'):
        i=m['i'];z=np.load(H/f'stamp{i}.npz')
        im,pt,pred,J=[z[k] for k in ['im','pt','center','J']]
        c,res=symmetry(im,pred,pt-pred)
        f=measure(res,pt,c,J)
        gf=pos(J@(np.array([f['x'],f['y']])-pred)) if 'x' in f else {}
        row=dict(i=i,band=m['band'],pivot=piv[m['band']],dataset=m['dataset'],utc=m['utc'],roll=m['roll'],**f,gaia_sep=gf.get('sep'),center_adjust_pix=np.linalg.norm(c-pred))
        data.append((c,res,J))
        np.savez_compressed(H/f'sym{i}.npz',c=c,res=res)
        rows.append(row)
    anchor=np.mean([[r['east'],r['north']] for r in rows[:2]],axis=0)
    for row,(c,res,J) in zip(rows,data):
        v=anchor*row['pivot']/piv['F146']
        fixed=c+np.linalg.solve(J,anchor);scaled=c+np.linalg.solve(J,v)
        row.update(anchor_sep=np.linalg.norm(anchor),scaled_sep=np.linalg.norm(v),fixed_DN=aperture(res,fixed),scaled_DN=aperture(res,scaled),**sector(res,c,J,anchor))
        if 'east' in row:
            x=np.array([row['east'],row['north']])
            row.update(error_fixed=np.linalg.norm(x-anchor),error_scaled=np.linalg.norm(x-v))
        print(row['i'],row['band'],row['reason'],*(round(row.get(k,np.nan),3) for k in ['sep','pa','gaia_sep','error_fixed','sector_r','sector_from_anchor','fixed_DN','scaled_DN','axis_ratio','contrast']))
    csvout('bands.csv',rows)
if __name__=='__main__':main()
