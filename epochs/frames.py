"""Image audit. All markers refer to sky positions, images kept on their native pixel grids."""
from basics import *
from archive import catalog,get,fits,plt,maximum_filter
from centroid import peak
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
navy='#0b1928';teal='#41f5df';gold='#ffd376';grey='#acbfd2';pink='#fd7da2'
def style():
 plt.rcParams.update({'figure.facecolor':navy,'axes.facecolor':navy,'axes.edgecolor':'#35536a','text.color':'#f4f7fc','xtick.color':grey,'ytick.color':grey,'axes.labelcolor':grey,'font.family':'DejaVu Sans','axes.titleweight':'bold'})
def stamp(ax,im,fix,w,limit=3.8):
    u,v=np.rint(fix).astype(int);sz=int(1.6*limit/np.min(np.linalg.norm(w.pixel_scale_matrix*3600,axis=0)))+1
    p=im[v-sz:v+sz+1,u-sz:u+sz+1]
    yy,xx=np.mgrid[v-sz:v+sz+2,u-sz:u+sz+2]-.5
    east,north=np.einsum('ij,jhw->ihw',w.pixel_scale_matrix*3600,np.array([xx-fix[0],yy-fix[1]]))
    lo,hi=np.nanpercentile(p,[5,99.9])
    ax.pcolormesh(east,north,np.arcsinh((p-lo)*15/max(hi-lo,1.e-7)),cmap='magma',vmin=0,vmax=np.arcsinh(15),rasterized=True)
    ax.set_xlim(limit,-limit);ax.set_ylim(-limit,limit);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
    ax.add_patch(Circle((0,0),.25,fill=False,edgecolor=teal,lw=1.5,zorder=6))
def run():
    style();cat=catalog();out=[]
    src=sorted([r for r in rows(B/'epoch_candidates.csv') if float(r['sep'])<.25],key=lambda x:x['date'])
    cases=[('08-20-18.635',src[0]),('08-20-39.069',src[1]),('07-58-46.705',src[2])]
    for band,suff in [('H','18-14-14.765'),('J','14-34-42.774'),('Y','16-17-25.853')]:
        rr=next(z for z in rows(B/'close_lists.csv') if z['band']==band and float(z['registered_sep' if band=='H' else 'comoving_sep'])<=.25)
        cases.append((suff,rr))
    fig,axes=plt.subplots(2,3,figsize=(11,8.5))
    fig.subplots_adjust(top=.842,bottom=.085,hspace=.32,wspace=.05,left=.04,right=.96)
    fig.text(.069,.94,'What the catalogs picked up',weight='bold',size=19)
    fig.text(.069,.895,'VISTA / VIRCAM    ·    7.6″ across    ·    North up, east left    ·    Individual brightness stretches',color=grey,size=10.8)
    for ax,(suff,z) in zip(axes.flat,cases):
        p=next(B.glob('img_ADP*T'+suff+'.fits'))
        r,im,c,fix,co,w=get(p,cat)
        isks='catid' in z
        off=np.array([float(z[k]) for k in (['east','north']if isks else ['registered_e','registered_n'])])
        band=z['filter']if isks else z['band']
        pt=co if band in ['J','Y'] else fix
        sig=max(float(r['seeing_px'])/2.355,.62)
        assert r['date']==(z['date'] if isks else z['utc'][:10])
        if isks:assert fits.getheader(p)['ORIGFILE']==z['original']
        fit=peak(im,pt,c,w,sig)
        prim=w.pixel_scale_matrix@(c-fix)*3600;com=w.pixel_scale_matrix@(co-fix)*3600
        yy,xx=np.where(maximum_filter(im,3)==im)
        loc=np.column_stack([xx,yy]);raw=np.min(np.linalg.norm((loc-pt)@w.pixel_scale_matrix.T*3600,axis=1))
        out.append(dict(file=p.name,date=r['date'],band=band,catalog='VIRAC2 rejected' if isks else z['product'],id=z['catid'] if isks else z['id'],hypothesis='fixed' if pt is fix else 'co',reg68=r['r68_arcsec'],catalog_fixed=np.linalg.norm(off),catalog_co=np.linalg.norm(off-com),closest_raw_as=raw,**fit))
        stamp(ax,im,fix,w)
        ax.plot(*prim,marker='+',color='white',ms=12,mew=1.5)
        ax.add_patch(Circle(com,.25,fill=False,edgecolor=pink,lw=1.3,ls='--'))
        ax.plot(*off,marker='x',color=gold,ms=8,mew=1.7)
        ax.set_title(r['date']+'   /   '+band,fontsize=11,loc='left',pad=8)
        ax.text(.038,.043,('VIRAC2  ' if isks else 'List row  ')+out[-1]['id'],color='#ffecbb',size=9,transform=ax.transAxes,bbox=dict(facecolor=navy,edgecolor='none',alpha=.85,pad=3))
        ax.plot([-3.3,-2.3],[-3.24,-3.24],color='white',lw=1.6);ax.text(-2.8,-3.03,'1″',ha='center',size=8)
    for x,clr,t in zip([.07,.31,.58,.77],[teal,pink,gold,'white'],['○   Fixed  #4116','◌   Moving with HD','×   Catalog row','+   HD 162720']):
        fig.text(x,.033,t,color=clr,size=11,weight='bold')
    fig.savefig(B/'frames.png',dpi=145);plt.close(fig);save('frame_audit.csv',out)
    for r in out:print(r['date'],r['band'],r.get('compact'),round(r['closest_raw_as'],3),round(r.get('miss',99),3))
    decaps()
def decaps():
    fig,axes=plt.subplots(2,3,figsize=(10,7))
    fig.subplots_adjust(top=.85,bottom=.1,hspace=.07,wspace=.05,left=.08,right=.92)
    fig.text(.1,.938,'DECaPS2   /   Optical images and residuals',size=16,weight='bold')
    fig.text(.1,.886,'10″ across   ·   North up, east left   ·   Ring = Roman position   ·   Cross = nearest catalog row',color=grey,size=10)
    res=[];target=rows(B/'public_decaps_sorted.csv')[0]
    for i,label in enumerate(['decaps2','decaps2-resid']):
        p=B/(label+'_cut.fits');f,h=fits.getdata(p,header=True);w=WCS(h).celestial
        assert sha(p)==read(p.with_suffix('.fits.log'))['sha256']
        point=w.world_to_pixel_values(a,d);e=(float(target['ra'])-a)*cd*3600;n=(float(target['dec'])-d)*3600
        for j,b in enumerate('grz'):
            im=f[j];ax=axes[i,j];stamp(ax,im,point,w,5.)
            ax.plot(e,n,marker='x',ms=9,mew=1.5,color=gold)
            ax.text(.04,.88,('Image' if not i else 'Residual')+'  /  '+b,color='white',transform=ax.transAxes,size=10,weight='bold',bbox=dict(facecolor=navy,edgecolor='none',alpha=.85))
            y,x=np.where((maximum_filter(im,3)==im)&(im>0))
            x0,y0=point;sep=np.hypot(x-x0,y-y0)*.27
            res.append(dict(layer=label,band=b,target_x=float(x0),target_y=float(y0),interpolated_value=map_coordinates(im,[[y0],[x0]],order=1)[0],nearest_positive_peak_as=sep.min()))
    fig.text(.1,.04,'Each image is stretched separately. Residuals show remaining structure after modeling.',color=grey,size=10)
    save('optical.csv',res);fig.savefig(B/'optical.png',dpi=125);plt.close(fig)
if __name__=='__main__':run()
