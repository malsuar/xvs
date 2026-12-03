"""Nonlinear coherent patch truth and shared-chip contamination sensitivity."""
from pathlib import Path
import numpy as np
from scipy.ndimage import percentile_filter,gaussian_filter1d
from scipy.special import softmax

from mixed_recovery_core import OrbitGeometry
from species_screen_core import observing_inputs
from xds.multiband import covered_interp
from xds.molecular import C,bin_average
from xds.nonlinear_atmosphere import temporal_basis
from xds.observing_contamination import time_whiten
from screen_species_information import SYSTEM


def contamination_components(root,observer,q):
    t=observer.geometry.geometry['time'];phase=2*np.pi*t/720
    axis=(30/365.25)**(2/3)*149597870.7;chord=axis*np.sin(phase)/695700
    mu=np.sqrt(1-chord**2);vp=2*np.pi*axis/(720*3600)*np.sin(phase)
    intensity=(1-.4*(1-mu)-.25*(1-mu)**2)/(1-.4/3-.25/6)
    depth=(SYSTEM.rp/695700)**2*intensity
    matrices=[[],[],[]]
    for s in observer.segments:
        sky,star=observing_inputs(root,'K');fine=s['fine'];wave=1e4/(s['pivot']*np.exp(fine/C))
        raw=covered_interp(wave,star[:,0],star[:,1])
        continuum=percentile_filter(raw,95,size=801,mode='nearest');local=np.clip(raw/continuum,.01,1.1)
        local=bin_average(fine,gaussian_filter1d(local,C/80000/np.sqrt(8*np.log(2))/.25,mode='nearest'),s['edges'])
        disk=1-s['nuisance'][3];tau=-np.log(s['transmission']);x=s['x']
        def shift(a,v):return np.interp(x-v,x,a,left=a[0],right=a[-1])
        stellar=[];optical=[];drift=[]
        for k in range(len(t)):
            back=shift(disk,-vp[k]);loc=1-(1-shift(local,2*chord[k]-vp[k]))*(1+.2*(1-mu[k]))
            stellar.append(depth[k]/(1-depth[k])*(loc/back-1))
            optical.append(shift(tau,-vp[k]+.1*t[k]));drift.append(shift(np.gradient(tau,x),-vp[k]+.1*t[k]))
        for target,value in zip(matrices,[stellar,optical,drift]):target.append(np.asarray(value))
    physical=np.stack([np.concatenate(parts,axis=1) for parts in matrices])
    reduced=observer.protect(physical)@q
    return physical,reduced


def trial_design():
    rows=[]
    for eta in [0.,1.]:
        for family in ['atmosphere','combined']:
            rows += [dict(stream='calibration',eta=eta,family=family,draw=i) for i in range(39)]
    for eta in [0.,.5,1.]:
        for family in ['atmosphere','combined']:
            rows += [dict(stream='validation',eta=eta,family=family,draw=i) for i in range(12)]
    for family,eta in [('clean_fixed_mid',.5),('combined_fixed_linear',0.),
                       ('combined_fixed_mid',.5),('combined_fixed_log',1.),('combined_random_mid',.5)]:
        rows += [dict(stream='injection',eta=eta,family=family,draw=i) for i in range(12)]
    return rows


def generate_trials(library,physical_contamination,reduced_contamination):
    recipes=__import__('json').loads(str(library['recipes']));geometry=OrbitGeometry(library)
    time=library['time'];basis=temporal_basis(time,5);q=library['q'];rank=q.shape[1]
    covariance=np.exp(-.5*((time[:,None]-time[None,:])/.7)**2)+1e-9*np.eye(len(time))
    chol=np.linalg.cholesky(covariance);draws=[];metadata=[];design=trial_design();signals=[]
    base=library['references'][0].sum(axis=0)
    for index,row in enumerate(design):
        sid={'calibration':0,'validation':1,'injection':2}[row['stream']]
        fi=['atmosphere','combined','clean_fixed_mid','combined_fixed_linear','combined_fixed_mid','combined_fixed_log','combined_random_mid'].index(row['family'])
        eta_id={0.:0,.5:1,1.:2}[row['eta']]
        rng=np.random.default_rng(np.random.SeedSequence([63240,sid,fi,eta_id,row['draw']]))
        logits=np.einsum('gak,tk->gta',rng.normal(0,.7,(2,3,5)),basis);logits[:,:,0]+=.7
        patch=softmax(logits,axis=-1)
        locations=[i for i,r in enumerate(recipes) if r['eta']==row['eta']]
        refs=library['references'][locations]
        atmosphere=np.einsum('gta,agtr->tr',patch,refs)-base
        phase=float(rng.uniform()) if row['family']=='combined_random_mid' else SYSTEM.phase_contact()
        moon=np.zeros_like(atmosphere);overlap=0
        if row['stream']=='injection':
            _,ti,g,w=geometry.orbit_weights([float(SYSTEM.period(3))],[phase],time,16)
            overlap=len(np.unique(ti))
            for a,location in enumerate(locations):
                values=w@library['shadows'][location]
                np.add.at(moon,ti,values*patch[g,ti,a,None])
        combined=row['family'].startswith('combined') or row['family']=='combined'
        z=chol@rng.normal(size=(len(time),3))
        retention=rng.uniform(.03,.15);optical=rng.uniform(.001,.005);drift=rng.uniform(.003,.015)
        weights=np.stack([retention*(1+.1*z[:,0]),optical*z[:,1],drift*z[:,2]])
        contaminants=np.einsum('kt,ktr->tr',weights,reduced_contamination) if combined else np.zeros_like(atmosphere)
        white=rng.normal(size=(len(time),rank));reference=rng.normal(size=rank)/np.sqrt(12)
        data=time_whiten(atmosphere+moon+contaminants+white+reference,12)
        stellar_peak=float(np.max(abs(weights[0,:,None]*physical_contamination[0]))*1e6) if combined else 0.
        telluric_peak=float(np.max(abs(weights[1,:,None]*physical_contamination[1]+weights[2,:,None]*physical_contamination[2]))*1e6) if combined else 0.
        metadata.append(dict(row,index=index,true_period=float(SYSTEM.period(3)) if row['stream']=='injection' else None,
            true_phase=phase if row['stream']=='injection' else None,overlap_exposures=overlap if row['stream']=='injection' else None,
            signal_norm=float(np.linalg.norm(time_whiten(moon,12))),stellar_peak_ppm=stellar_peak,telluric_peak_ppm=telluric_peak))
        draws.append(data);signals.append(time_whiten(moon,12))
    return np.stack(draws),metadata,np.stack(signals)
