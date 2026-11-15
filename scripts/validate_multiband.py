"""Independent direct spectra and fine-grid checks before blind calibration."""
import hashlib
import json
from pathlib import Path
import numpy as np
from build_favorable_libraries import AXES, spectra_from_tau
from build_multiband_libraries import tau_band, spectral_grid, geometry, SYSTEM
from validate_favorable_libraries import direct_geometry
from multiband_common import load_band
from observing_contamination_pilot import templates
from xds.favorable_systems import SystemShadow
from xds.local_spline_atmosphere import LocalSplineAtmosphere
from xds.multiband import BANDS, observing_templates, arm_budget
from xds.observing_contamination import time_whiten


def direct(root,band,geo,p,step=.25):
    nu,_,edges,fine=spectral_grid(band,step)
    reference=np.zeros((len(geo['time']),len(nu)));moon=np.zeros_like(reference)
    scale=(SYSTEM.rp/695700)**2*((1+SYSTEM.outer_thickness)**2-1)
    for g in range(2):
        tau,w,_=tau_band(root,SYSTEM,geo,SYSTEM.temperature+80*p[g,0],band,step)
        # spectra_from_tau's Gaussian sampling is .25 km/s; for the refined
        # check evaluate on the same grid with an independently integrated LSF.
        if step==.25:
            profiles=spectra_from_tau(tau,w,p[g,1],fine,edges,geo['shifts']+1.5*p[g,2])
        else:
            from scipy.ndimage import gaussian_filter1d
            from xds.molecular import C,cubic_shifted_bin_average
            a=np.einsum('q,rqv->rv',w,-np.expm1(-np.exp(np.log(3)*p[g,1])*tau))
            a=gaussian_filter1d(a,C/1e5/np.sqrt(8*np.log(2))/step,axis=-1,mode='constant',truncate=8.)
            profiles=np.array([cubic_shifted_bin_average(fine,row,edges,geo['shifts']+1.5*p[g,2]) for row in a])
        reference+=scale*geo['full'][g].reshape(len(reference),-1)@profiles.reshape(-1,len(nu))
        moon-=scale*geo['missing'][g].reshape(len(reference),-1)@profiles.reshape(-1,len(nu))
    return reference,moon


def main():
    root=Path(__file__).resolve().parents[1];folder=root/'outputs/multiband_cache/validation';folder.mkdir(parents=True,exist_ok=True)
    path=folder/'geometry.npz'
    times=load_band(root,'K')['time']
    if not path.exists():np.savez_compressed(path,**direct_geometry(SYSTEM,times))
    geo=dict(np.load(path));rng=np.random.default_rng(63182);reports=[]
    refined_path=folder/'combined_geometry.npz'
    if not refined_path.exists():
        np.savez_compressed(refined_path,**direct_geometry(SYSTEM,times,nr=144,na=720,order=32))
    refined_geo=dict(np.load(refined_path))
    for band in BANDS:
        saved=load_band(root,band.name);tpl=observing_templates(root,band,saved['wavenumber'])
        values,budget,keep=arm_budget(tpl)
        def norm(a):return float(np.linalg.norm(time_whiten(a[:,keep]/values['sigma'][keep],12)))
        if band.name=='K':
            old=templates(root,saved)
            agreement={k:float(np.max(abs(tpl[k]-old[k]))) for k in ['transmission','radiance','disk','local','nuisance']}
            if not all(np.allclose(tpl[k],old[k],rtol=1e-10,atol=1e-10) for k in agreement):
                raise RuntimeError('K observing input changed')
            previous=json.loads((root/'docs/favorable_lowg_neptune_radius_validation.json').read_text())
            report=dict(band='K',passed=previous['passed'],budget=budget,K_agreement=agreement,
                inherited_checks='favorable_lowg_neptune_radius_validation.json',
                library_sha256=hashlib.sha256((root/'outputs/favorable_lowg_neptune_radius_fast.npz').read_bytes()).hexdigest())
        else:
            shadow=SystemShadow(AXES,saved['shadow_library'],saved['left'],saved['centers'],saved['rotation'],SYSTEM)
            model=LocalSplineAtmosphere(AXES,saved['library'],times,5);checks=[]
            points=[np.zeros((2,3)),rng.uniform(-.8,.8,(2,3)),rng.uniform(-.8,.8,(2,3))]
            for i,p in enumerate(points):
                ref,signal=direct(root,band,geo,p)
                trajectory=np.repeat(p[:,None,:],len(times),axis=1)
                fields,_=model.fields_at(trajectory,False)
                pred=np.sum(fields[:,:,0],axis=0)@saved['basis'].T
                moon=shadow.signal(trajectory,float(SYSTEM.period(3)),SYSTEM.phase_contact(),times,order=16)@saved['basis'].T
                row=dict(test=i,reference_error=norm(pred-ref),moon_error=norm(moon-signal),
                    moon_relative_error=float(np.linalg.norm(moon-signal)/np.linalg.norm(signal)))
                checks.append(row);print(band.name,'off-grid',row,flush=True)
                if i==0:base=(ref,signal)
            finer=direct(root,band,geo,np.zeros((2,3)),.125)
            spectral=dict(reference_error=norm(finer[0]-base[0]),moon_error=norm(finer[1]-base[1]))
            refined=direct(root,band,refined_geo,np.zeros((2,3)))
            spatial=dict(reference_error=norm(refined[0]-base[0]),moon_error=norm(refined[1]-base[1]),
                moon_relative_difference=float(np.linalg.norm(refined[1]-base[1])/np.linalg.norm(base[1])))
            passed=(max(max(r['reference_error'],r['moon_error']) for r in checks)<.1 and
                max(spectral.values())<.1 and spatial['reference_error']<.1 and spatial['moon_error']<.1 and
                spatial['moon_relative_difference']<.02)
            report=dict(band=band.name,passed=bool(passed),budget=budget,off_grid=checks,spectral_refinement=spectral,
                combined_refinement=spatial,
                spatial_checks='144 radial cells,720 azimuths,32 exposure nodes versus72/480/16; new wavelength-dependent radial weights',
                library_sha256=hashlib.sha256((root/f'outputs/multiband_{band.name}.npz').read_bytes()).hexdigest())
        reports.append(report)
        (root/f'docs/multiband_{band.name}_validation.json').write_text(json.dumps(report,indent=2)+'\n')
        if not report['passed']:raise RuntimeError('refine before calibrating, never skip failed trials')
    (root/'docs/multiband_validation.json').write_text(json.dumps(dict(passed=True,bands=reports),indent=2)+'\n')
    print('ALL BANDS PASSED',flush=True)


if __name__=='__main__':main()
