from basics import *
from frames import plt,style,teal,gold,pink,grey,navy
def chart():
    style();fig,ax=plt.subplots(1,2,figsize=(11,4.8))
    fig.subplots_adjust(top=.72,bottom=.21,left=.07,right=.96,wspace=.26)
    fig.text(.04,.9,'How much motion can the images accommodate?',size=18,weight='bold')
    fig.text(.04,.81,'76 additional nights   /   0.25″ search radius    ·    360 directions per speed    ·    Annual parallax included',size=11,color=grey)
    rr=rows(B/'trajectories.csv')
    for j,(pc,color,desc,xt) in enumerate([(100,gold,'100 pc   /   nearby dwarf example',[0,10,20,30]),(8000,teal,'8 kpc   /   distant giant example',[0,50,100,150,200])]):
        x,mn,med,mx=np.array([[float(r[k]) for k in ['transverse_kms','min_hits','median_hits','max_hits']]for r in rr if int(r['pc'])==pc]).T
        a=ax[j];a.fill_between(x,mn,mx,alpha=.19,color=color);a.plot(x,med,lw=2,color=color,marker='o',ms=4)
        a.set_title(desc,loc='left',pad=9,color=color,fontsize=11)
        a.set_ylim(-2,48);a.set_xlim(-max(x)*.025,max(x)*1.035);a.set_xticks(xt)
        a.set_yticks([0,10,20,30,42]);a.grid(axis='y',alpha=.18);a.set_axisbelow(True)
        a.spines[['top','right']].set_visible(False)
        a.set_xlabel('Transverse speed  (km/s)')
    ax[0].set_ylabel('Nights with a nearby peak')
    fig.text(.07,.042,'Dots mark the median. Shading spans the lowest and highest counts across directions. The two speed scales differ.',color=grey,size=10)
    fig.savefig(B/'motion.png',dpi=140);plt.close(fig)
if __name__=='__main__':chart()
