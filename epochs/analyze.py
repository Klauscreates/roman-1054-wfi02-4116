"""Check each per-epoch VIRCAM source table against the independent Gaia frame and the targeted VISTA image fits."""
from basics import *
from astropy.io import fits
from astropy.time import Time
from scipy.spatial import cKDTree
from motion import calc
from collections import Counter,defaultdict
import warnings
warnings.filterwarnings('ignore',category=fits.verify.VerifyWarning)
def project(x,y):return np.column_stack(((np.array(x,dtype=float)-a)*3600*cd,(np.array(y,dtype=float)-d)*3600))
gaia=rows(P/'gaia_local.csv')
gaa,ged,gea,gnd=np.array([[float(t[k]) for k in ('ra','de','pmx','pmy')]for t in gaia]).T
ref0=project(gaa,ged);motion=np.column_stack((gea,gnd))/1000
def register(xy,t):
 ep=ref0+motion*(t.jyear-2016)
 r=np.linalg.norm(ep,axis=1)
 ref=ep[(r>6)&(r<35)]
 tree=cKDTree(xy);shift=np.zeros(2)
 for radius in [.85,.55,.38,.30,.25]:
    dist,js=tree.query(ref+shift)
    delta=xy[js]-ref
    keep=(dist<radius)&(np.bincount(js)[js]==1)
    # Rematch the retained candidates when unrelated faint Gaia sources map to the same detection.
    if keep.sum()<15:
        counts=Counter(js[dist<radius])
        keep=np.array([(d<radius and counts[j]==1) for d,j in zip(dist,js)])
    if keep.sum()<8:return np.zeros(2),0,None
    shift=np.median(delta[keep],axis=0)
 scatter=np.percentile(np.linalg.norm(delta[keep]-shift,axis=1),68)
 return shift,int(keep.sum()),float(scatter)
ph={r['file']:r for r in rows(P/'centroids.csv')if r['hypothesis']=='fixed'}
frames=rows(P/'archival_positions.csv')
def group(p):
 with fits.open(p) as f:
    h=f[0].header;name=h['ORIGFILE'];t=Time(h['MJD-OBS'],format='mjd')
    band=h.get('FILTER','');parent=name.replace('_tl_cat.fits','').replace('_cat.fits','')
    row=dict(table=p.stem[4:],original=name,band=band,utc=t.isot,epoch_key=parent,product='tile' if '_tl_' in name else 'pawprint',mjd=t.mjd)
    rec=calc(t);com=np.array([-rec['fixed_minus_comoving_east_as'],-rec['fixed_minus_comoving_north_as']])
    prim=np.array([-rec['fixed_east_as'],-rec['fixed_north_as']])
    out=[];refs=[]
    for hdu in f[1:]:
        z=hdu.data
        if z is None or len(z)==0:continue
        cols=z.names
        if 'RA2000' in cols:
            row['product']='merged PSF' if 'PSFPHOT' in name else 'merged VVV'
            xy=project(z['RA2000'],z['DEC2000'])
        elif 'RA' not in cols:
            assert 'KSPROBVAR' in cols
            continue
        else:
            assert hdu.columns['RA'].unit.upper().startswith('RAD')
            xy=project(np.rad2deg(z['RA'].astype(float)),np.rad2deg(z['DEC'].astype(float)))
        ok=np.all(np.isfinite(xy),axis=1)
        sh,n,err=register(xy[ok],t)
        refs.append(dict(**row,ext=hdu.name,rows=len(z),n_ref=n,r68_as=err,shift_e=sh[0],shift_n=sh[1]))
        adj=xy-sh;seps=np.linalg.norm(adj,axis=1);raw=np.linalg.norm(xy,axis=1)
        if not ok.any():continue
        for j in np.flatnonzero(ok&((raw<5)|(seps<5)|(seps==np.nanmin(seps)))):
            de, dn=adj[j];r=dict(**refs[-1],table_row=int(j+1),id=str(int(z['Sequence_number'][j])) if 'Sequence_number' in cols else str(int(z['SOURCEID'][j])),raw_e=xy[j,0],raw_n=xy[j,1],raw_sep=raw[j],registered_e=de,registered_n=dn,registered_sep=seps[j] if n>=15 else '',reg_ra=a+de/(cd*3600),reg_dec=d+dn/3600,comoving_sep=np.linalg.norm(adj[j]-com),HD_sep=np.linalg.norm(adj[j]-prim))
            for nm in ['X_coordinate','Y_coordinate','Classification','Statistic','Error_bit_flag','Av_conf','Ellipticity','Aper_flux_3','Aper_flux_3_err','J','H','KS']:
                if nm in cols:r[nm]=float(z[nm][j])
            out.append(r)
    return refs,out
def run():
 index=rows(B/'all_index.csv');ac=[];near=[]
 for job in index:
    p=B/('tbl_'+job['key']+'.fits')
    if not p.exists():continue
    assert sha(p)==read(p.with_suffix('.fits.log'))['sha256']
    refs,out=group(p)
    ac.extend(refs);near.extend(out)
 save('registrations.csv',ac)
 near.sort(key=lambda r:float(r['registered_sep']) if r['registered_sep']!='' else 999)
 save('neighbors.csv',near)
 print('products',len(index),len(ac),Counter(r['product']for r in ac),'low registration',sum(r['n_ref']<15 for r in ac),flush=True)
 for kind in ['pawprint','tile','merged PSF','merged VVV']:
    tab=[r for r in near if r['product']==kind and r['registered_sep']!='']
    print(kind,[(s,sum(r['raw_sep']<=s for r in tab),sum(r['registered_sep']<=s for r in tab)) for s in [.25,.35,.5,.75]],flush=True)
    for r in tab[:4]:print(r['original'],r['band'],r['id'],*[round(r[k],3) for k in ['raw_sep','registered_sep','HD_sep']],r.get('Classification'),r.get('Error_bit_flag'),flush=True)
 linked=[]
 for f in frames:
    p=P/f['file'];h=fits.getheader(p,0)
    eg=h.get('ORIGFILE','').replace('_tl.fits.fz','').replace('.fits.fz','')
    t=next((r for r in ph.values() if r['file']==f['file']),None)
    found=[r for r in near if r['epoch_key']==eg and r['band']==f['band'] and r['registered_sep']!='']
    row=dict(file=f['file'],date=f['date'],band=f['band'],img_key=eg,image_pass=t['spatial_pass']if t else '',image_sep=t['miss'] if t else '',catalogs=len(set(q['table'] for q in found)))
    if found:
        rr=min(found,key=lambda r:r['registered_sep'])
        row.update(table=rr['table'],product=rr['product'],id=rr['id'],sep=rr['registered_sep'],to_peak=np.hypot(rr['registered_e']-float(t['east']),rr['registered_n']-float(t['north'])) if t else '')
    linked.append(row)
 save('image_join.csv',linked)
if __name__=='__main__':run()
