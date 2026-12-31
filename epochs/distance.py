"""Descriptive motions, not upper limits. Illustrative photometric distances, not parallax distances."""
from basics import *
from motion import Time,zero,E,N,get_body_barycentric
from collections import defaultdict
def nights(sample):
 s=defaultdict(list)
 for r in sample:s[r['date']].append([float(r['mjd']),1000*float(r['east']),1000*float(r['north'])])
 return [dict(date=k,n=len(v),mjd=t,east_mas=x,north_mas=y) for k,v in sorted(s.items()) for t,x,y in [np.mean(v,axis=0)]]
def slope(sample,pc=np.inf):
 t,x,y=np.array([[r['mjd'],r['east_mas'],r['north_mas']]for r in sample]).T
 dt=(t-zero.utc.mjd)/365.25
 rel=get_body_barycentric('earth',Time(t,format='mjd')).xyz.to_value('AU')-get_body_barycentric('earth',zero).xyz.to_value('AU')[:,None]
 par=-np.array([E@rel,N@rel])*1000/pc
 xy=np.array([x,y])-par
 mu=(xy@dt)/(dt@dt)
 # A cross-survey offset shifts all the historic points together.
 sys=np.abs(np.sum(dt)/(dt@dt))
 return dict(nights=len(dt),east=mu[0],north=mu[1],total=np.linalg.norm(mu),shift50=50*sys,shift100=100*sys,median_residual_mas=np.median(np.linalg.norm(xy-mu[:,None]*dt,axis=0)),max_parallax_term_mas=max(np.linalg.norm(par,axis=0)))
def run():
 original=[r for r in rows(P/'centroids.csv') if r['hypothesis']=='fixed']
 chosen=[r for r in original if r['spatial_pass']=='True']
 nt=nights(chosen);save('nightly.csv',nt)
 leave=[slope(nt[:i]+nt[i+1:])['total'] for i in range(len(nt))]
 res=dict(reference=zero.isot,description='Slopes in mas/yr anchored at Roman. Centered searches favor low motion. Not a parallax fit, limit, or posterior.',sample=len(chosen),median_arcsec=np.median([float(t['miss'])for t in chosen]),selected=slope(nt),leave_one_out=[min(leave),max(leave)],including_failed_centered=slope(nights(original)),first_mjd=nt[0]['mjd'])
 grid=[]
 for k,T,g,dist0,radii,masses in [('dwarf',2800,5.,99.18,[.1,.15,.20],[.075,.1,.12]),('giant',4800,2.5,8200,[5,7,10],[.8,1.,1.5])]:
    matches=[r for r in rows(P/'fits.csv') if r['kind']==k and int(r['T_K'])==T and float(r['logg'])==g and float(r['beta'])==2]
    nom=next(r for r in matches if r['aperture']=='nominal')
    factor=dist0/float(nom['conditional_radius_Rsun'])
    for reason,rs in [('assumed radius',radii),('mass plus model gravity',[np.sqrt(27420*m/10**g) for m in masses])]:
        for radius in rs:
            pc=factor*radius; sl=slope(nt,pc)
            dists=[radius*dist0/float(r['conditional_radius_Rsun']) for r in matches]
            grid.append(dict(kind=k,T_K=T,logg=g,A1=float(nom['A1']),assumption=reason,Rsun=radius,implied_Msun=radius**2*10**g/27420,pc=pc,aperture_pc_low=min(dists),aperture_pc_high=max(dists),parallax_mas=1000/pc,mu_e=sl['east'],mu_n=sl['north'],mu_total=sl['total'],v_t_kms=sl['total']*pc*.00474047,mu_for_30=30000/(4.74047*pc),arcsec_16yr_30=16*30/(4.74047*pc),arcsec_16yr_100=16*100/(4.74047*pc),max_parallax_term_mas=sl['max_parallax_term_mas']))
    res[k]=dict(score=float(nom['score']),A1=float(nom['A1']),pc_per_Rsun=factor,at_8000pc_Rsun=8000/factor,at_100pc_Rsun=100/factor)
 save('distances.csv',grid);dump('motion_test.json',res)
 print(json.dumps(res,indent=1))
 for t in grid:print(t['kind'],*[round(t[x],3)for x in ('Rsun','implied_Msun','pc','mu_total','v_t_kms','aperture_pc_low','aperture_pc_high')])
if __name__=='__main__':run()
