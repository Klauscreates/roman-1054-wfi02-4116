"""Refit the surface spectra in flux units, explicitly freeing the earlier dwarf A1 ceiling."""
from basics import *
def run():
    f=np.load(P/('binned_input.npz' if (P/'binned_input.npz').exists() else 'model_inputs.npz'))
    t=rows(P/'sed.csv');obs=np.array([float(r['flux_mJy'])for r in t]);s=np.array([float(r['sensitivity_mJy'])for r in t])
    model=rows(P/'model_metadata.csv')
    grid=np.arange(0,3.01,.01)
    w=f['wavelength_A']/10000
    att=10**(-.4*grid[:,None]*w[None,:]**-2)
    out=[]
    for j,r in enumerate(model):
        T=int(r['T_K']);g=float(r['logg'])
        if (T,g) not in [(2800,5.),(4800,2.5),(4800,3.)]:continue
        spectra=(att*f['flux_surface_mJy'][j])@f['response'].T
        best=np.sum(spectra*obs/s**2,axis=1)/np.sum((spectra/s)**2,axis=1)
        score=np.sum(((obs-best[:,None]*spectra)/s)**2,axis=1)
        for mode,i in [('requested',15 if T==2800 else 115),('refitted',np.argmin(score))]:
            coeff=6.957e10/3.08567758e18/np.sqrt(best[i])
            radius=(100 if T==2800 else 8000)/coeff
            mass=.1 if T==2800 else 1.
            out.append(dict(mode=mode,T_K=T,logg=g,A1=grid[i],score=score[i],pc_per_Rsun=coeff,Rsun_at_100_or_8000pc=radius,implied_Msun=10**g*radius**2/27420,reference_Msun=mass,pc_at_ref_mass=coeff*np.sqrt(27420*mass/(10**g))))
    save('flux_check.csv',out)
    for u in out:print(u['mode'],u['T_K'],*[round(float(v),4)for v in list(u.values())[2:]])
    c=read(B/'motion_test.json')
    for r in out:
        if r['mode']=='requested' and r['logg']!=3:assert np.isclose(r['pc_per_Rsun'],c['dwarf' if r['T_K']==2800 else 'giant']['pc_per_Rsun'])
if __name__=='__main__':run()
