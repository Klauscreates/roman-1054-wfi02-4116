"""Plot the VISTA FITS cutouts from the v1.0.0 evidence package. Usage: python site/observations.py path-to-extracted-bundle"""
from pathlib import Path
import sys, json, csv
src=Path(sys.argv[1]).resolve()
root=Path(__file__).resolve().parents[1]
docs=root/'docs'
docs.mkdir(exist_ok=True)
sys.path.insert(0,str(src/'physical'))
from archive import catalog, get, calc, Time, P, a, d, cos, np, plt, map_coordinates
from matplotlib import colormaps
from matplotlib.colors import AsinhNorm
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
E=src/'epochs'
def rows(file):return list(csv.DictReader(file.open(encoding='utf8')))
cat=catalog()
data=rows(E/'new_test.csv')
tests=rows(E/'compact_test.csv')
assert len(data)==len(tests)==76 and sum(t['accepted']=='True' for t in tests)==34
assert sum(t['fixed']=='True' for t in data)==42 and all(t['co']=='False' for t in data)
bg='#081522'; ink='#f3f6fc'; dim='#b3c6d9'; green='#5af1cf'; amber='#ffb363'; navy='#344b61'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'figure.facecolor':bg})
def chart():
    fig=plt.figure(figsize=(12,6.45),dpi=150)
    fig.text(.05,.91,'ROMAN 1054    /    WFI02–4116',color=green,fontsize=12,weight='bold')
    fig.text(.95,.91,'ESO   •   VISTA   /   VVV + VVVX',color=dim,fontsize=11,ha='right')
    fig.text(.048,.805,'Does the faint spot move with the star?',size=26.5,weight='bold')
    z=rows(P/'centroids.csv')
    for i,date in enumerate(['2010-04-23','2012-03-18','2014-08-14']):
        r=next(t for t in z if t['date']==date and t['hypothesis']=='fixed')
        assert r['spatial_pass']=='True'
        meta,im,c,fix,co,w=get(P/r['file'],cat);v=calc(Time(float(r['mjd']),format='mjd'))
        offset=[meta['reg_x'],meta['reg_y']]
        y,x=np.mgrid[-2.45:4.05:400j,-3.25:3.25:400j]
        u,vv=w.world_to_pixel_values(a-x/(3600*cos),d+y/3600)
        f=map_coordinates(im,[vv+offset[1],u+offset[0]],order=1)
        left=.050+i*.304
        ax=fig.add_axes([left,.225,.290,.290*12/6.45])
        ax.imshow(f-np.median(im),origin='lower',extent=(-3.25,3.25,-2.45,4.05),cmap='magma',norm=AsinhNorm(linear_width=1450,vmin=0,vmax=7900))
        for xx,yy,clr,dash,rad in [(0,0,green,'-',.52),(v['fixed_minus_comoving_east_as'],-v['fixed_minus_comoving_north_as'],amber,'--',.40)]:
            for color,width in [('#142134',3.6),(clr,2.0)]:
                ax.add_patch(Circle((xx,yy),rad,edgecolor=color,ls=dash,fill=False,lw=width))
        ax.plot(v['fixed_east_as'],-v['fixed_north_as'],marker='+',color='white',ms=11,mew=1.7)
        ax.plot([-2.9,-1.9],[-2.04,-2.04],color='white',lw=1.6)
        ax.text(-1.75,-2.17,'1″',size=10,weight='bold')
        ax.text(.04,.92,date,transform=ax.transAxes,weight='bold',fontsize=11,bbox=dict(facecolor=bg,alpha=.86,pad=3,edgecolor='none'))
        ax.axis('off')
    for x,key,label,clr in [(.05,'○','Fixed sky position',green),(.36,'◌','Moving with the star',amber),(.69,'+','HD 162720',ink)]:
        fig.text(x,.134,key,fontsize=21,va='center',weight='bold',color=clr)
        fig.text(x+.037,.134,label,fontsize=13.3,va='center',color=clr,weight='bold')
    fig.text(.05,.046,'Three selected infrared observations   ·   North up, east left   ·   Dark cores are saturated   ·   Identity unresolved',color=dim,size=10.6)
    fig.savefig(docs/'vista-comparison.png');plt.close(fig)
def counts():
    fig=plt.figure(figsize=(12,6.45),dpi=150)
    fig.text(.05,.91,'ROMAN 1054    /    WFI02–4116',color=green,fontsize=12,weight='bold')
    fig.text(.95,.91,'ESO   •   VISTA   /   2011–2018',color=dim,fontsize=11,ha='right')
    fig.text(.048,.79,'Where did the light show up?',size=28,weight='bold')
    fig.text(.05,.712,'76 additional nights. Each square is one night, in date order. The search radius was 0.25″.',color=dim,size=13.5)
    for i,(title,arr,clr) in enumerate([('At the fixed sky position',[r['fixed']=='True'for r in data],green),('Also passed the stricter test',[r['accepted']=='True'for r in tests],'#8eb9ff'),('Moving with HD 162720',[r['co']=='True' for r in data],amber)]):
        y=.575-i*.174
        fig.text(.05,y,title,fontsize=13.5,color=ink,va='center',weight='bold')
        fig.text(.947,y,str(sum(arr)),fontsize=26,color=clr,va='center',weight='bold',ha='right')
        for k,ok in enumerate(arr):
            x=.421+k%38*.01192;yy=y+.003-(k//38)*.023
            fig.add_artist(Rectangle((x,yy),.0098,.0183,transform=fig.transFigure,facecolor=clr if ok else navy,edgecolor='none'))
    fig.text(.05,.102,'34 of the 42 peaks also passed shape and contrast checks on two detectors.',color=ink,size=13)
    fig.text(.05,.046,'The observations favor a separate source. Its identity and distance are still open questions.',color=dim,size=12)
    fig.savefig(docs/'night-counts.png');plt.close(fig)
def viewer():
    nights=[]
    for t,j in zip(data,tests):
        assert t['file']==j['file'] and t['date']==j['date']
        meta,im,c,fix,co,w=get(E/t['file'],cat)
        xx,yy=np.rint(fix).astype(int)
        patch=im[yy-17:yy+18,xx-17:xx+18]
        assert patch.shape==(35,35) and np.all(np.isfinite(patch))
        # Intervals are fixed in the detector. Normalize only the display, leaving test statistics unchanged.
        norm=AsinhNorm(linear_width=1450,vmin=0,vmax=7900,clip=True)
        b=np.rint(norm(patch-np.median(im))*255).astype('uint8')
        mat=w.pixel_scale_matrix*3600*np.array([[-1],[1]])
        def tosky(q):return np.round(mat@(q-fix),5).tolist()
        nights.append(dict(date=t['date'],chip=j['ext'].split('CHIP')[-1],fixed=t['fixed']=='True',compact=j['accepted']=='True',closest=round(float(t['closest']),3),moving=round(float(t['co_sep']),3),primary=tosky(c),co=tosky(co),origin=tosky(np.array([xx-17.5,yy-17.5])),m=mat.round(7).flatten().tolist(),pixels=b.tobytes().hex()))
    lut=np.rint(colormaps['magma'](np.linspace(0,1,256))[:,:3]*255).astype('uint8')
    save=dict(palette=['#'+v.tobytes().hex()for v in lut],nights=nights)
    (docs/'observations.js').write_text('const vista = '+json.dumps(save,separators=(',',':'))+';\n',encoding='utf8')
    print(len(nights),'nights and two scientific figures')
if __name__=='__main__':chart();counts();viewer()
