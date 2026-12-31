"""Solar-metallicity PHOENIX spectra through SVO WFI response curves. Shape-only models with free angular scale."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from lib import *
from astropy.io import fits
from astropy.io.votable import parse_single_table
def run():
    q=[r for r in rows(P/'photometry.csv') if r['uJy']]
    names=[r['band'] for r in q]
    assert names==['F087','F106','F129','F146','F158','F184','F213']
    radii=['ap17','uJy','ap29'];colors=np.array([[float(s[k]) for s in q] for k in radii])/1000
    err=np.array([float(r['sensitivity_uJy']) for r in q])/1000
    measured=[]
    profiles=[]
    for j,row in enumerate(q):
        t=parse_single_table(P/(row['band']+'.xml')).to_table()
        w=np.array(t['Wavelength']);throughput=np.array(t['Transmission'])
        piv=np.sqrt(np.trapezoid(throughput*w,w)/np.trapezoid(throughput/w,w))/10000
        profiles.append((w,throughput))
        measured.append(dict(band=names[j],i=row['i'],pivot_um=piv,flux_mJy=colors[1,j],sensitivity_mJy=err[j],ratio_to_F158=colors[1,j]/colors[1,4],AB_aperture=-2.5*np.log10(colors[1,j]/3631000)))
    output('sed.csv',measured)
    if (P/'binned_input.npz').exists():
        frozen=np.load(P/'binned_input.npz')
        meta=[dict(kind=r['kind'],logg=float(r['logg']),T_K=int(r['T_K']),bolometric_ratio=float(r['bolometric_ratio'])) for r in rows(P/'model_metadata.csv')]
        return fitgrid(meta,frozen['wavelength_A'],frozen['flux_surface_mJy'],frozen['response'],names,colors,err)
    # Bin the spectra on a 10-Angstrom grid. F_lambda in erg/s/cm^2/A at the stellar surface.
    scalegrid=np.arange(7000,25000,10.)
    spectra=[];meta=[]
    for file in rows(P/'spectra.csv'):
        path=P/'atmospheres'/file['name'];assert sha(path)==file['sha256']
        temp=int(path.stem.split('_')[1])
        with fits.open(path) as fitsfile:
            z=fitsfile[1].data;wl=z['WAVELENGTH']
            for kind,g in [('dwarf',50),('giant',25),('giant',30),('dwarf',55)]:
                if kind=='giant' and temp<3000:continue
                if kind=='dwarf' and temp>4200:continue
                if f'g{g}' not in z.dtype.names:continue
                fl=z[f'g{g}'];integral=np.trapezoid(fl,wl)/(5.670374419e-5*temp**4)
                if not (.75<integral<1.25):continue
                edges=np.r_[scalegrid-5,scalegrid[-1]+5]
                mask=(wl>edges[0]-5)&(wl<edges[-1]+5)
                # Integral per bin with trapezoidal wavelength integration.
                x=wl[mask];y=fl[mask];integ=np.r_[0,np.cumsum(np.diff(x)*(y[1:]+y[:-1])/2)]
                binned=np.diff(np.interp(edges,x,integ))/10
                fluxnu=binned*scalegrid**2/2.99792458e18*1e26 # mJy at the surface
                spectra.append(fluxnu)
                meta.append(dict(kind=kind,logg=g/10,T_K=temp,bolometric_ratio=integral))
    assert len(meta)>=35
    spectra=np.array(spectra)
    responses=np.array([np.interp(scalegrid,w,f,left=0,right=0)/scalegrid for w,f in profiles])
    responses/=responses.sum(axis=1,keepdims=True)
    np.savez_compressed(P/'model_inputs.npz',wavelength_A=scalegrid,flux_surface_mJy=spectra,response=responses)
    output('model_metadata.csv',meta)
    fitgrid(meta,scalegrid,spectra,responses,names,colors,err)
def fitgrid(meta,w,S,R,names,colors,err):
    grid=np.arange(0,6.01,.05)
    records=[]
    for beta in [1.6,2.,2.3]:
        att=10**(-.4*grid[:,None]*(w[None,:]/10000.)**(-beta))
        models=(S[:,None,:]*att[None,:,:])@R.T
        for j,label in enumerate(['small','nominal','large']):
            y=colors[j];weight=1./err**2
            scale=np.sum(models*weight*y,axis=-1)/np.sum(models**2*weight,axis=-1)
            score=np.sum((scale[:,:,None]*models-y)**2*weight,axis=-1)
            for i,m in enumerate(meta):
                amin=0.;amax=.15 if m['kind']=='dwarf' else 6.
                sub=np.flatnonzero((grid>=amin)&(grid<=amax+1e-6))
                k=sub[np.argmin(score[i,sub])]
                rad=scale[i,k]**.5*(99.18 if m['kind']=='dwarf' else 8200)*3.08567758e18/6.957e10
                row=dict(**m,aperture=label,beta=beta,A1=grid[k],score=score[i,k],conditional_radius_Rsun=rad,**dict(zip(names,scale[i,k]*models[i,k])))
                records.append(row)
    output('fits.csv',records)
    best=[]
    for kind in ['dwarf','giant']:
        sel=[r for r in records if r['kind']==kind and r['aperture']=='nominal' and r['beta']==2.]
        b=min(sel,key=lambda v:v['score'])
        best.append(b)
        print('best',kind,b['T_K'],b['logg'],round(b['A1'],2),round(b['score'],2),round(b['conditional_radius_Rsun'],3))
        for v in [r for r in sorted(sel,key=lambda t:t['score']) if r['logg']==b['logg']][:9]:print(v['T_K'],round(v['A1'],2),round(v['score'],2))
    output('examples.csv',best)
if __name__=='__main__':run()
