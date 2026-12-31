"""Sensitivity to primary mask, local gradients, and PSF selection. Same 76 nights."""
from basics import *
from archive import catalog,get,fits,maximum_filter,plt
from centroid import peak,contrast
from collections import Counter
from frames import stamp,style,teal,gold,pink,Circle,grey,navy
from distance import slope,nights
def run():
    cat=catalog();data=[];pictures={};all_ctrl=[];unmasked=[]
    for t in rows(B/'new_test.csv'):
        p=B/t['file'];r,im,c,fix,co,w=get(p,cat)
        sig=max(float(r['seeing_px'])/2.355,.62)
        y,x=np.where(maximum_filter(im,3)==im);pts=np.column_stack((x,y))
        sky=lambda x:x@w.pixel_scale_matrix.T*3600
        prim=sky(c-fix)
        for e,n in sky(pts-fix):
            if np.hypot(e,n)<=1.5:
                unmasked.append(dict(date=t['date'],mjd=t['mjd'],raw_e=e,raw_n=n,HD_sep=np.linalg.norm([e,n]-prim)))
        angles=np.deg2rad(np.arange(20,350,10));u,v=fix-c
        ctr=c+np.column_stack((u*np.cos(angles)-v*np.sin(angles),v*np.cos(angles)+u*np.sin(angles)))
        values=np.array([contrast(im,j,sig) for j in ctr]);th=np.percentile(values,95)
        check=peak(im,fix,c,w,sig)
        val=contrast(im,fix,sig)
        controls=[int(peak(im,j,c,w,sig).get('compact',False)) if vv>max(th,0) else 0 for j,vv in zip(ctr,values)]
        all_ctrl.append(controls)
        ok=check.get('compact',False) and val>max(th,0)
        nrow=dict(date=t['date'],mjd=t['mjd'],file=p.name,ext=fits.getheader(p,1).get('EXTNAME',''),seeing_px=r['seeing_px'],**check,net_stat=val,p95=th,accepted=bool(ok),control_pass=sum(controls),fixed_unmasked=np.min(np.linalg.norm(sky(pts-fix),axis=1)),moving_unmasked=np.min(np.linalg.norm(sky(pts-co),axis=1)))
        data.append(nrow)
        if ok:pictures[r['date']]=(im,fix,prim,sky(co-fix),w)
    save('compact_test.csv',data)
    save('unmasked.csv',unmasked)
    pos=[v for v in data if v['accepted']];sh=slope(nights(pos))
    out=dict(accepted=len(pos),median_as=np.median([r['miss'] for r in pos]),fixed_unmasked=sum(int(r['fixed_unmasked']<.25)for r in data),co_unmasked=sum(int(r['moving_unmasked']<.25)for r in data),slope=sh,control_pass=sum(sum(x)for x in all_ctrl),max_angle_count=max(np.sum(all_ctrl,axis=0)),detectors=Counter(v['ext']for v in pos),by_year=Counter(v['date'][:4] for v in pos))
    print(out,flush=True);dump('stress.json',out)
    style();fig,axes=plt.subplots(1,3,figsize=(10.2,4.35))
    fig.subplots_adjust(top=.81,bottom=.09,wspace=.05,left=.035,right=.965)
    fig.text(.035,.92,'Three additional nights with a compact peak',size=16,weight='bold')
    for ax,i in zip(axes,[0,len(pos)//2,-1]):
        date=pos[i]['date'];im,fix,prim,com,w=pictures[date]
        stamp(ax,im,fix,w,3.7);ax.plot(*prim,marker='+',ms=13,mew=1.5,color='white')
        ax.add_patch(Circle(com,.25,fill=False,edgecolor=pink,lw=1.4,ls='--'))
        ax.set_title(date,fontsize=11,loc='left')
    fig.text(.035,.04,'First, middle and last passing night   /   Cyan ring = #4116    ·    Dashed = co-motion    ·    White cross = HD 162720',color=grey,size=10)
    fig.savefig(B/'positives.png',dpi=150);plt.close(fig)
if __name__=='__main__':run()
