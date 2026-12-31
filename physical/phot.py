from lib import *
from bands import measure
from scipy.ndimage import gaussian_filter,maximum_filter
import warnings
warnings.filterwarnings('ignore',message='All-NaN slice encountered')
def width(x):
    return np.nanpercentile(abs(x-np.nanmedian(x)),50)*1.4826
def ap(im,p,rad=2.2,ann=(4.,6.)):
    x,y=np.rint(p).astype(int)
    vals=im[y-7:y+8,x-7:x+8]
    if vals.shape!=(15,15):return np.nan
    yy,xx=np.mgrid[-7:8,-7:8];r=np.hypot(xx+x-p[0],yy+y-p[1])
    wt=np.clip(rad+.5-r,0,1)
    sel=(r>=ann[0])&(r<ann[1]);sky=vals[sel]
    if np.isfinite(sky).sum()<.65*len(sky) or np.any((wt>0)&~np.isfinite(vals)):return np.nan
    return np.nansum((vals-np.nanmedian(sky))*wt)
def standards(i):
    if (P/'standards_input.csv').exists():
        data=[{k:float(v) for k,v in r.items()} for r in rows(P/'standards_input.csv') if int(float(r['i']))==i]
        return data,np.load(P/'frozen_pixels.npz')[f'dq{i}']
    m=obs[i];cal,raw=paths(i);z=np.load(cal)
    assert sha(cal)==m['l2_sha256']
    desc=read(cal.parent/(m['dataset']+'.json'))
    b=next(r for r in desc['samples'] if r['rank']==24296)['bounds']
    x,y=np.array(m['raw_sample']['origin_L2'])-b[:2]
    q=np.load(stamp(i));im=q['im'];h,w=im.shape
    sl=np.s_[y:y+h,x:x+w];dq=z['dq'][sl]
    l2=np.where((dq&7)==0,z['data'][sl],np.nan)
    fl=gaussian_filter(np.nan_to_num(im-np.nanmedian(im)),.65)
    yy,xx=np.where((fl==maximum_filter(fl,9))&(fl>135)&(fl<10000))
    stars=[]
    for x,y in zip(xx,yy):
        if np.linalg.norm(q['center']-[x,y])<75 or min(x,y,h-y,w-x)<10:continue
        if np.any(dq[y-2:y+3,x-2:x+3]&7):continue
        p=im[y-1:y+2,x-1:x+2];tmp=np.clip(p-np.nanmedian(im),0,None)
        if not np.all(np.isfinite(tmp)) or tmp.sum()==0:continue
        v,u=np.indices((3,3))-1
        c=np.array([x+(u*tmp).sum()/tmp.sum(),y+(v*tmp).sum()/tmp.sum()])
        core=ap(l2,c,2.2);full=ap(l2,c,4,(5,7))
        small=ap(im,c,2.2)
        if not (small>1350 and full>400 and .55<core/full<1.08 and 1.8<small/core<4.5):continue
        stars.append(dict(i=i,x=c[0],y=c[1],l2core=core,l2total=full,rawcore=small,rate22=full/small,rate17=full/ap(im,c,1.7),rate29=full/ap(im,c,2.9)))
    if i in [2,10] and (P/f'wide{i}.npz').exists():
        z=np.load(P/f'wide{i}.npz');arr=z['raw'];pixels=z['xy'];rates=np.where((z['dq']&7)==0,z['cal'],np.nan)
        center=np.array(m['raw_sample']['origin_L2'])+q['pt']
        local_count=len(stars)
        stars=[]
        for j in np.argsort(np.linalg.norm(pixels-center,axis=1)):
            if np.linalg.norm(pixels[j]-center)<75:continue
            cut=arr[j];rate=rates[j]
            p=cut[7:10,7:10];tmp=np.clip(p-np.nanmedian(cut),0,None)
            if not np.all(np.isfinite(tmp)) or tmp.sum()==0:continue
            v,u=np.indices((3,3))-1
            c=np.array([8+(u*tmp).sum()/tmp.sum(),8+(v*tmp).sum()/tmp.sum()])
            core=ap(rate,c,2.2);full=ap(rate,c,4,(5,7))
            small=ap(cut,c,2.2)
            if not (small>1350 and full>400 and .55<core/full<1.08 and 1.8<small/core<4.5):continue
            stars.append(dict(i=i,x=pixels[j,0],y=pixels[j,1],l2core=core,l2total=full,rawcore=small,rate22=full/small,rate17=full/ap(cut,c,1.7),rate29=full/ap(cut,c,2.9)))
            if len(stars)==65:break
        print('wide sample',i,local_count,len(stars))
    return sorted(stars,key=lambda v:-v['rawcore'])[:65],dq
def run():
    stars=[];out=[];noise=[]
    for i in [6,10,7,8,0,1,2,5,9,4]:
        if not (P/f'models{i}.npz').is_file():continue
        std,dq=standards(i)
        stars.extend(std)
        z=np.load(P/f'models{i}.npz');im=z['t'];mods=z['models'];ctr=z['c'];J=z['J'];p=ctr+z['dc']
        f=read(P/f'l2_{i}.json')['photometry'];factor=f['conversion_megajanskys']*abs(np.linalg.det(J))*(np.pi/648000)**2*1.e12
        # The median of individual templates suppresses unrelated reference-field sources.
        res=im-np.nanmedian(mods,axis=0)
        m=measure(res,p,ctr,J)
        pos=np.array([m['x'],m['y']]);dp=pos-ctr
        r=dict(i=i,band=obs[i]['band'],nstandards=len(std),nrefs=len(mods),fit=m['reason'],axis=m['axis_ratio'],east=m['east'],north=m['north'],uJy_per_DNs=factor,cal_frac=f['conversion_megajanskys_uncertainty']/f['conversion_megajanskys'])
        pt=np.load(P/'frozen_pixels.npz')[f'pt{i}'] if (P/'frozen_pixels.npz').exists() else np.load(stamp(i))['pt']
        ki=pt+pos-p
        u,v=np.rint(ki).astype(int);r['dq_sat_5x5']=np.count_nonzero(dq[v-2:v+3,u-2:u+3]&2)
        if not std:
            print('no suitable calibrators',i);out.append(r);continue
        for k in [17,22,29]:
            a1=np.array([s[f'rate{k}'] for s in std])
            wt=np.nanmedian(a1)*factor
            r[f'ap{k}']=ap(res,pos,k/10)*wt
            r[f'rate{k}']=np.nanmedian(a1)
            if k==22:
                r['field_scatter']=width(a1)/np.nanmedian(a1)
                r['raw_over_DNs']=np.median([s['rawcore']/s['l2core'] for s in std])
                r['template_uJy']=width(np.array([ap(im-b,pos)*wt for b in mods]))
                r['uJy']=r['ap22']
                r['position_sensitivity']=abs(r['uJy']-ap(res,ctr+np.linalg.solve(J,[-1.362,-.518]))*wt)
                for t in np.deg2rad(np.arange(20,360,10)):
                    pt=ctr+np.array([dp[0]*np.cos(t)-dp[1]*np.sin(t),dp[0]*np.sin(t)+dp[1]*np.cos(t)])
                    noise.append(dict(i=i,angle=round(np.rad2deg(t)),uJy=ap(res,pt)*wt))
                r['ring_uJy']=width(np.array([s['uJy'] for s in noise if s['i']==i]))
        r['aperture_uJy']=max(abs(r['uJy']-r['ap17']),abs(r['uJy']-r['ap29']))
        r['sensitivity_uJy']=np.linalg.norm([r[k] for k in ('aperture_uJy','ring_uJy','position_sensitivity','template_uJy')]+[r['uJy']*v for v in [r['cal_frac'],r['field_scatter'],.10]])
        print(i,r['band'],len(std),m['reason'],*(round(r[k],2) for k in ['raw_over_DNs','field_scatter','ap17','ap22','ap29','template_uJy','ring_uJy','position_sensitivity','sensitivity_uJy']),flush=True)
        out.append(r)
    output('photometry.csv',out);output('calibrators.csv',stars);output('ring.csv',noise)
if __name__=='__main__':run()
