"""Direct off-grid shadows and explicit versus batched orbital-score checks."""
import hashlib
import json
from pathlib import Path

import numpy as np

from mixed_recovery_core import PilotBank,OrbitGeometry,make_forward,project_null
from mixed_species_core import MixtureState
from species_screen_core import FourierGeometry
from screen_species_information import SYSTEM
from xds.terminator import build_projected_annulus
from xds.geometry import sky_basis
from xds.rotation import line_of_sight_velocity
from xds.cell_blocking import blocked_cell_fractions
from xds.config import StellarSurfaceConfig
from xds.stellar_surface import background_intensity
from xds.observing_contamination import time_whiten
from xds.orbit_search import bounded_improvement


def direct_orbit(time,period,phase):
    nr=72;na=480;h=SYSTEM.outer_thickness;grid=build_projected_annulus(na,nr,h)
    velocity=line_of_sight_velocity(grid.positions,SYSTEM.v_eq,90.,0.,(-1.,0.,0.),'observer')
    shifts=np.arange(-np.ceil(max(abs(velocity))/.25)*.25,np.ceil(max(abs(velocity))/.25)*.25+.125,.25)
    idx=np.clip(np.floor((velocity-shifts[0])/.25).astype(int),0,len(shifts)-2)
    f=(velocity-shifts[idx])/.25;flat=np.repeat(np.arange(nr),na)*len(shifts)+idx
    def hist(w):
        return (np.bincount(flat,weights=w*(1-f),minlength=nr*len(shifts))+
                np.bincount(flat+1,weights=w*f,minlength=nr*len(shifts))).reshape(nr,-1)
    star=StellarSurfaceConfig(695700/SYSTEM.rp,(30/365.25)**(2/3)*149597870.7/SYSTEM.rp,720.,u1=.4,u2=.25)
    u,_,_=sky_basis((-1.,0.,0.));full=np.zeros((2,len(time),nr,len(shifts)));missing=np.zeros_like(full)
    nodes,weights=np.polynomial.legendre.leggauss(16)
    for ti,t in enumerate(time):
        for n,w in zip(nodes,weights):
            tq=t+n/24;center=-SYSTEM.separation(period)*np.cos(2*np.pi*(tq/period+phase))
            blocked=blocked_cell_fractions(na,nr,h,center*u,SYSTEM.moon_radius,order=32)
            intensity=background_intensity(grid.positions,tq,star)
            for g,region in enumerate([velocity<0,velocity>=0]):
                value=grid.weights*intensity*region*w/2
                full[g,ti]+=hist(value);missing[g,ti]+=hist(value*blocked)
    return dict(full=full,missing=missing,time=time,nr=nr,na=na,shifts=shifts)


def main():
    root=Path(__file__).resolve().parents[1]
    lib=dict(np.load(root/'outputs/mixed_recovery_library.npz'));geometry=OrbitGeometry(lib)
    meta=json.loads((root/'docs/mixed_recovery_library.json').read_text())
    if hashlib.sha256((root/'outputs/mixed_recovery_library.npz').read_bytes()).hexdigest()!=meta['sha256']:
        raise RuntimeError('mixed library changed')
    folder=root/'outputs/mixed_recovery_cache'/str(lib['build_key'])/'audit';folder.mkdir(parents=True,exist_ok=True)
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    comparisons=[]
    p0=float(SYSTEM.period(3));phase0=SYSTEM.phase_contact()
    for label,period,phase,eta,recipe in [('nominal_linear',p0,phase0,0.,0),
                                         ('nominal_log',p0,phase0,1.,3),
                                         ('off_grid_midpoint',p0*1.03,(phase0+.017)%1,.5,6)]:
        if label.startswith('nominal'):
            direct=dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz'))
        else:
            path=folder/'off_grid_geometry.npz'
            if path.exists():direct=dict(np.load(path))
            else:
                direct=direct_orbit(lib['time'],period,phase);np.savez_compressed(path,**direct)
        model=make_forward(root,intervals,FourierGeometry(direct),eta)
        exact=-model.protect(model.fields(MixtureState()))[2:].sum(axis=0)@lib['q']
        _,ti,_,weights=geometry.orbit_weights([period],[phase],lib['time'],16)
        approximation=np.zeros_like(exact);np.add.at(approximation,ti,weights@lib['shadows'][recipe])
        err=float(np.linalg.norm(time_whiten(approximation-exact,12)))
        relative=float(np.linalg.norm(approximation-exact)/np.linalg.norm(exact))
        comparisons.append(dict(test=label,period=period,phase=phase,noise_norm_error=err,relative_error=relative))
        print('DIRECT',comparisons[-1],flush=True)
    bank=PilotBank(geometry,lib['time'],lib['shadows'][0]@lib['shadow_rotation'],lib['shadow_rotation'],lib['null_basis'],folder/'score')
    rng=np.random.default_rng(63239)
    bank.periods=np.r_[p0,np.geomspace(*bank.limits,15)]
    bank.phases=np.r_[phase0,rng.uniform(size=15)];bank.n_templates=len(bank.periods)
    bank.build()
    data=np.stack([project_null(rng.normal(size=(48,lib['q'].shape[1])),lib['null_basis']) for _ in range(2)])
    bank.score_batch(data);errors=[]
    for draw in range(2):
        for i,(period,phase) in enumerate(zip(bank.periods,bank.phases)):
            z=time_whiten(bank.point_values(period,phase)@lib['shadow_rotation'].T,12)
            z=project_null(z,lib['null_basis'])
            score,_=bounded_improvement(np.sum(z*data[draw]),np.sum(z*z))
            errors.append(abs(float(score)-bank.batch_scores[draw,i]))
    values=time_whiten(bank.point_values(p0,phase0)@lib['shadow_rotation'].T,12)
    known=float(np.linalg.norm(project_null(values,lib['null_basis'])))
    passed=bool(max(c['noise_norm_error'] for c in comparisons)<.1 and
                max(c['relative_error'] for c in comparisons)<.02 and max(errors)<1e-4 and
                meta['orthogonality_error']<1e-9)
    report=dict(passed=passed,direct_checks=comparisons,explicit_score_max_error=max(errors),
        known_nominal_orbit_residual_norm=known,joint_spectral_rank=lib['q'].shape[1],null_rank=lib['null_basis'].shape[1],
        midpoint_not_used_to_fit_null_or_spectral_basis=True,
        thresholds='0.1 noise units / 2% direct shadow; 1e-4 score; 1e-9 orthogonality')
    (root/'docs/mixed_recovery_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)
    if not passed:raise RuntimeError('mixed recovery audit failed: do not calibrate')


if __name__=='__main__':main()
