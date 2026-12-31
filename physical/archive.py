from motion import *
import gzip
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from scipy.ndimage import gaussian_filter,maximum_filter,map_coordinates
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore',category=FITSFixedWarning)
def catalog():
 path=P/'gaia_local.csv'
 if not path.exists():
    src=H.parents[1]/'atlas/stars_data/wfi_gaia/WFI02.tsv.gz'
    ls=[l.strip('\n').split('\t') for l in gzip.open(src,'rt') if l.strip() and not l.startswith('#')][3:]
    members=[dict(source=s,ra=x,de=y,pmx=pmx,pmy=pmy) for s,x,y,pmx,pmy in ls if np.hypot((float(x)-a)*cos,float(y)-d)<.024 and pmx.strip() and pmy.strip()]
    output('gaia_local.csv',members)
 return np.array([[float(r[k]) for k in ('ra','de','pmx','pmy')] for r in rows(path)]).T
def align(w,t,im,cat):
    x,y,u,v=cat
    dt=(t.tcb.jyear-2016)/3600000
    pts=np.column_stack(w.world_to_pixel_values(x+u*dt/cos,y+v*dt))
    pts=pts[(np.linalg.norm(pts-np.array(im.shape)/2,axis=1)>30)&(np.abs(pts-np.array(im.shape)/2).max(axis=1)<122)]
    sm=gaussian_filter(im.astype(float),.65)
    yy,xx=np.where((maximum_filter(sm,5)==sm)&(sm>np.nanmedian(im)+3*np.nanmedian(abs(im-np.nanmedian(im)))))
    sig=np.array([sm[yy,xx-1],sm[yy,xx],sm[yy,np.minimum(xx+1,im.shape[1]-1)]])
    def sub(s):return np.clip(.5*(s[0]-s[2])/(s[0]-2*s[1]+s[2]+1e-9),-.5,.5)
    peaks=np.column_stack([xx+sub(sig),yy+sub([sm[yy-1,xx],sm[yy,xx],sm[np.minimum(yy+1,im.shape[0]-1),xx]])])
    tree=cKDTree(peaks);shift=np.zeros(2)
    for lim in [1.9,1.25,.95,.85]:
        dist,j=tree.query(pts+shift)
        dif=peaks[j]-pts
        ok=dist<lim
        shift=np.median(dif[ok],axis=0)
    scatter=np.percentile(np.linalg.norm(dif[ok]-shift,axis=1),68)
    return shift,int(ok.sum()),float(scatter)
def get(p,cat):
    hd=fits.getheader(p,1);im=fits.getdata(p,1).astype(float);w=WCS(hd).celestial
    t=Time(hd['MJD-OBS'],format='mjd')
    v=calc(t);log=read(p.with_suffix('.fits.log'));assert log['sha256']==sha(p)
    off,n,rms=align(w,t,im,cat)
    def pos(r,d):return np.array(w.world_to_pixel_values(r,d))+off
    c=pos(v['primary_ra'],v['primary_dec']);fix=pos(a,d);co=pos(v['comoving_ra'],v['comoving_dec'])
    row=dict(file=p.name,band=hd.get('FILTER') or fits.getheader(p).get('FILTER') or ('Ks' if float(log['em_min'])>1.9e-6 else 'check'),date=t.isot[:10],obs_id=log['obs_id'],resolution=float(log['s_resolution']),seeing_px=hd.get('SEEING'),matches=n,r68_arcsec=rms*.34,reg_x=off[0],reg_y=off[1],primary_x=c[0],primary_y=c[1],fixed_x=fix[0],fixed_y=fix[1],co_x=co[0],co_y=co[1],gap=v['hypotheses_gap_as'],fixed_sep=v['fixed_sep_as'])
    return row,im,c,fix,co,w
def run():
    cat=catalog()
    data=sorted([get(p,cat) for p in P.glob('ADP*.fits')],key=lambda e:e[0]['date'])
    fig,axs=plt.subplots(5,4,figsize=(12,15))
    for ax,(r,im,c,fix,co,w) in zip(axs.flat,data):
        x,y=np.rint(c).astype(int);patch=im[y-15:y+16,x-15:x+16]
        ax.imshow(im,origin='lower',cmap='magma',interpolation='nearest',vmin=np.percentile(patch,6),vmax=np.percentile(patch,99))
        ax.set_xlim(x-14,x+14);ax.set_ylim(y-14,y+14)
        ax.scatter(*fix,s=230,facecolors='none',edgecolors='#23fbff');ax.scatter(*co,s=230,facecolors='none',edgecolors='#2bff7b');ax.scatter(*c,marker='+',color='white')
        ax.set_title(r['date']+'  '+str(r['band']));ax.axis('off')
        print(r['date'],r['band'],r['matches'],round(r['r68_arcsec'],3),np.round([r['reg_x'],r['reg_y']],2))
    for ax in axs.flat[len(data):]:ax.axis('off')
    fig.tight_layout();fig.savefig(P/'inspect.png',dpi=94);plt.close(fig)
    output('archival_positions.csv',[r[0] for r in data])
if __name__=='__main__':run()
