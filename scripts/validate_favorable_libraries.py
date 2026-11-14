"""Independent direct spectra, contact integration and numerical refinements."""
import json
import hashlib
from dataclasses import dataclass,asdict
from pathlib import Path
import numpy as np
from build_favorable_libraries import radial_tau,spectra_from_tau
from favorable_recovery import load_system,instrument_budget
from observing_contamination_pilot import templates
from xds.favorable_systems import SYSTEMS,PilotSystem
from xds.terminator import build_projected_annulus
from xds.geometry import sky_basis
from xds.rotation import line_of_sight_velocity
from xds.config import StellarSurfaceConfig
from xds.stellar_surface import background_intensity
from xds.cell_blocking import blocked_cell_fractions
from xds.molecular import C
from xds.observing_contamination import time_whiten


@dataclass(frozen=True)
class ExtendedSystem(PilotSystem):
    @property
    def outer_thickness(self):return super().outer_thickness*1.25


def direct_geometry(system,time,nr=72,na=480,order=16):
    h=system.outer_thickness;grid=build_projected_annulus(na,nr,h)
    velocity=line_of_sight_velocity(grid.positions,system.v_eq,90.,0.,(-1.,0.,0.),'observer')
    shifts=np.arange(-np.ceil(max(abs(velocity))/.25)*.25,np.ceil(max(abs(velocity))/.25)*.25+.125,.25)
    idx=np.clip(np.floor((velocity-shifts[0])/.25).astype(int),0,len(shifts)-2)
    frac=(velocity-shifts[idx])/.25;flat=np.repeat(np.arange(nr),na)*len(shifts)+idx
    def hist(w):
        return (np.bincount(flat,weights=w*(1-frac),minlength=nr*len(shifts))+
            np.bincount(flat+1,weights=w*frac,minlength=nr*len(shifts))).reshape(nr,-1)
    star=StellarSurfaceConfig(695700/system.rp,(30/365.25)**(2/3)*149597870.7/system.rp,720.,u1=.4,u2=.25)
    u,_,_=sky_basis((-1.,0.,0.));full=np.zeros((2,len(time),nr,len(shifts)));missing=np.zeros_like(full)
    nodes,weights=np.polynomial.legendre.leggauss(order)
    period=float(system.period(3));phase=system.phase_contact()
    for ti,t in enumerate(time):
        for n,w in zip(nodes,weights):
            tq=t+n/24;center=-3*np.cos(2*np.pi*(tq/period+phase))
            blocked=blocked_cell_fractions(na,nr,h,center*u,system.moon_radius,order=32)
            intensity=background_intensity(grid.positions,tq,star)
            for g,region in enumerate([velocity<0,velocity>=0]):
                value=grid.weights*intensity*region*w/2
                full[g,ti]+=hist(value);missing[g,ti]+=hist(value*blocked)
    return dict(full=full,missing=missing,time=time,nr=nr,na=na,shifts=shifts)


def direct_state(root,system,geometry,wavenumber,p,spherical=True):
    x=C*np.log(wavenumber/4300);dv=C/1e5
    edges=np.r_[x-dv/2,x[-1]+dv/2];fine=np.arange(edges[0]-60,edges[-1]+60,.25)
    scale=(system.rp/695700)**2*((1+system.outer_thickness)**2-1)
    reference=np.zeros((len(geometry['time']),len(x)));signal=np.zeros_like(reference)
    for g in range(2):
        tau,w=radial_tau(root,system,geometry,system.temperature+80*p[g,0],fine,spherical=spherical)
        profiles=spectra_from_tau(tau,w,p[g,1],fine,edges,geometry['shifts']+1.5*p[g,2])
        reference+=scale*geometry['full'][g].reshape(len(reference),-1)@profiles.reshape(-1,len(x))
        signal-=scale*geometry['missing'][g].reshape(len(reference),-1)@profiles.reshape(-1,len(x))
    return reference,signal


def run():
    root=Path(__file__).resolve().parents[1]
    validation_key=hashlib.sha256(Path(__file__).read_bytes()+(root/'src/xds/favorable_systems.py').read_bytes()).hexdigest()[:16]
    for si,system in enumerate(SYSTEMS):
        saved,shadow,model=load_system(root,system);tpl=templates(root,saved)
        sigma,_=instrument_budget(tpl,3.);keep=(tpl['transmission']>=.3)&(tpl['disk']>=.2)
        def norm(x):return float(np.linalg.norm(time_whiten(x[:,keep]/sigma[keep],12)))
        folder=root/'outputs/favorable_runs/validation'/validation_key;folder.mkdir(parents=True,exist_ok=True)
        path=folder/f'{system.name}_geometry.npz'
        if path.exists():geometry=dict(np.load(path))
        else:
            geometry=direct_geometry(system,model.time);np.savez_compressed(path,**geometry)
        rng=np.random.default_rng([63161,si]);points=[np.zeros((2,3)),rng.uniform(-.8,.8,(2,3)),rng.uniform(-.8,.8,(2,3))]
        checks=[];base=None
        for k,p in enumerate(points):
            ref,signal=direct_state(root,system,geometry,saved['wavenumber'],p)
            if k==0:base=(ref,signal)
            trajectory=np.repeat(p[:,None,:],len(model.time),axis=1)
            fields,_=model.fields_at(trajectory,derivatives=False)
            prediction=np.sum(fields[:,:,0],axis=0)@saved['basis'].T
            moon=shadow.signal(trajectory,float(system.period(3)),system.phase_contact(),model.time,order=16)@saved['basis'].T
            row=dict(test=k,reference_error_noise_norm=norm(prediction-ref),moon_error_noise_norm=norm(moon-signal),
                moon_relative_error=float(np.linalg.norm(moon-signal)/np.linalg.norm(signal)))
            checks.append(row);print(system.name,'off-grid',row,flush=True)
        # Refine angular, radial, temporal and domain choices together, plus
        # a separate radial check; these do not enter the MC selection.
        refinements=[]
        for label,nr,na,order,extended in [('radial',144,480,16,False),('combined',144,720,32,False),('domain',90,480,16,True)]:
            test_system=ExtendedSystem(**asdict(system)) if extended else system
            cache=folder/f'{system.name}_{label}.npz'
            if cache.exists():geo=dict(np.load(cache))
            else:
                geo=direct_geometry(test_system,model.time,nr,na,order);np.savez_compressed(cache,**geo)
            ref,signal=direct_state(root,test_system,geo,saved['wavenumber'],np.zeros((2,3)))
            row=dict(refinement=label,reference_difference_noise_norm=norm(ref-base[0]),
                moon_difference_noise_norm=norm(signal-base[1]),moon_relative_difference=float(np.linalg.norm(signal-base[1])/np.linalg.norm(base[1])))
            refinements.append(row);print(system.name,row,flush=True)
        flat_ref,flat_moon=direct_state(root,system,geometry,saved['wavenumber'],np.zeros((2,3)),spherical=False)
        passed=bool(max(r['reference_error_noise_norm'] for r in checks)<.1 and
            max(r['moon_error_noise_norm'] for r in checks)<.1 and
            max(r['reference_difference_noise_norm'] for r in refinements)<.1 and
            max(r['moon_relative_difference'] for r in refinements)<.02)
        report=dict(passed=passed,validation_key=validation_key,off_grid=checks,refinements=refinements,
            library_sha256=hashlib.sha256((root/f'outputs/favorable_{system.name}.npz').read_bytes()).hexdigest(),
            spherical_vs_constant_g_reference_relative_difference=float(np.linalg.norm(base[0]-flat_ref)/np.linalg.norm(flat_ref)),
            spherical_vs_constant_g_moon_relative_difference=float(np.linalg.norm(base[1]-flat_moon)/np.linalg.norm(flat_moon)),
            basis_hash_note='No old-signal amplitude scaling; direct uncompressed off-grid spectra',
            tolerance='off-grid map errors<0.1 actual-noise units; shadow spatial/domain differences<2%')
        (root/f'docs/favorable_{system.name}_validation.json').write_text(json.dumps(report,indent=2)+'\n')
        if not passed:raise RuntimeError('validation failed: refine numerical model before calibration')


if __name__=='__main__':run()
