"""Recompute LTE slant columns and blocked geometry for each synthetic system.

Wind translations share a fine velocity grid. Opacity is calculated once per
temperature/radius, then abundance saturation and all shifts are evaluated.
The old spectral basis is reused ONLY subject to new direct-spectrum checks.
"""
import argparse
import hashlib
import json
from dataclasses import asdict
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import voigt_profile
from xds.favorable_systems import SYSTEMS,stellar_moments_system
from xds.terminator import build_projected_annulus
from xds.geometry import sky_basis
from xds.rotation import line_of_sight_velocity
from xds.cell_blocking import blocked_cell_fractions
from xds.molecular import C,load_co_lines,cubic_shifted_bin_average
from xds.config import StellarSurfaceConfig
from xds.stellar_surface import background_intensity


AXES=[np.linspace(-1,1,n) for n in [5,7,13]]


def geometry(system,nr=72,na=480,n_positions=257,n_modes=160):
    h=system.outer_thickness;grid=build_projected_annulus(na,nr,h)
    velocity=line_of_sight_velocity(grid.positions,system.v_eq,90.,0.,(-1.,0.,0.),'observer')
    shifts=np.arange(-np.ceil(max(abs(velocity))/.25)*.25,np.ceil(max(abs(velocity))/.25)*.25+.125,.25)
    index=np.clip(np.floor((velocity-shifts[0])/.25).astype(int),0,len(shifts)-2)
    fraction=(velocity-shifts[index])/.25;flat=np.repeat(np.arange(nr),na)*len(shifts)+index
    def histogram(w):
        return (np.bincount(flat,weights=w*(1-fraction),minlength=nr*len(shifts))+
            np.bincount(flat+1,weights=w*fraction,minlength=nr*len(shifts))).reshape(nr,-1)
    time=(np.arange(48)+.5)/12-2
    star=StellarSurfaceConfig(695700*system.star_radius_solar/system.rp,
        ((system.planet_period_days/365.25)**2*system.star_mass_solar)**(1/3)*149597870.7/system.rp,
        24*system.planet_period_days,u1=.4,u2=.25)
    nodes,quad=np.polynomial.legendre.leggauss(16)
    full=np.zeros((2,len(time),nr,len(shifts)))
    for ti,t in enumerate(time):
        weights=sum(w*background_intensity(grid.positions,t+n/24,star) for n,w in zip(nodes,quad))/2
        for g,region in enumerate([velocity<0,velocity>=0]):full[g,ti]=histogram(grid.weights*weights*region)
    centers=np.linspace(max(0.,1-system.moon_radius),1+h+system.moon_radius,n_positions)
    u,v,_=sky_basis((-1.,0.,0.));sky_u=grid.positions@u;sky_v=grid.positions@v
    kernels=[]
    for sign in [-1,1]:
        for center in sign*centers:
            blocked=blocked_cell_fractions(na,nr,h,center*u,system.moon_radius,order=24)
            du=(sky_u-center)/system.moon_radius
            for moment in [np.ones_like(du),du,du**2,(sky_v/system.moon_radius)**2]:
                kernels.append(histogram(grid.weights*blocked*moment).ravel())
    kernels=np.array(kernels)
    rng=np.random.default_rng(63160);rank=n_modes+32
    q=np.linalg.qr(kernels@rng.normal(size=(kernels.shape[1],rank)),mode='reduced')[0]
    q=np.linalg.qr(kernels@(kernels.T@q),mode='reduced')[0]
    a,s,b=np.linalg.svd(q.T@kernels,full_matrices=False)
    left=(q@a[:,:n_modes]).reshape(2,n_positions,4,n_modes)
    modes=(s[:n_modes,None]*b[:n_modes]).reshape(n_modes,nr,len(shifts))
    error=float(np.linalg.norm(kernels-left.reshape(-1,n_modes)@modes.reshape(n_modes,-1))/np.linalg.norm(kernels))
    return dict(full=full,modes=modes,left=left,centers=centers,time=time,shifts=shifts,
        radius=np.sqrt(1+(np.arange(nr)+.5)*((1+h)**2-1)/nr),nr=nr,na=na,geometry_error=error)


def optical_depth(nu,lines,temperature,pressure,column):
    """CO Voigt optical depth; expose tau before abundance saturation."""
    speed=np.hypot(np.sqrt(1.380649e-23*temperature/(28*1.66053906660e-27))/1000,1.)
    widths=lines.wavenumber*speed/C
    gamma=lines.gamma_ref*.85*pressure*(296/temperature)**lines.temperature_exponent
    tau=np.zeros_like(nu)
    for center,strength,s,g in zip(lines.wavenumber,lines.strength,widths,gamma):
        cutoff=max(100*s,100*g);lo,hi=np.searchsorted(nu,[center-cutoff,center+cutoff])
        tau[lo:hi]+=column*strength*voigt_profile(nu[lo:hi]-center,s,g)
    return tau


def radial_tau(root,system,geo,temp,fine,order=4,spherical=True):
    lines=load_co_lines(root/'data/exomol/CO_Li2015',temp)
    nu=4300*np.exp(fine/C)
    nodes,w=np.polynomial.legendre.leggauss(order)
    edges=np.linspace(1,(1+system.outer_thickness)**2,geo['nr']+1)
    r=np.sqrt((edges[:-1,None]+edges[1:,None])/2+(np.diff(edges)[:,None]/2)*nodes)
    h0=system.scale_height*temp/system.temperature
    tau=[]
    for row in r:
        values=[]
        for radius in row:
            exponent=system.rp/h0*(1-1/radius) if spherical else (radius-1)*system.rp/h0
            pressure=.001*np.exp(-exponent)
            height=h0*radius**2 if spherical else h0
            column=1e-4*pressure*1e5/(1.380649e-23*temp)/1e6*np.sqrt(2*np.pi*radius*system.rp*1e5*height*1e5)
            values.append(optical_depth(nu,lines,temp,pressure,column))
        tau.append(values)
    return np.array(tau),w/2


def spectra_from_tau(tau,w,p_abundance,fine,edges,shifts):
    absorption=np.einsum('q,rqv->rv',w,-np.expm1(-np.exp(np.log(3)*p_abundance)*tau))
    broadened=gaussian_filter1d(absorption,C/1e5/np.sqrt(8*np.log(2))/.25,axis=-1,mode='constant',truncate=8.)
    return np.array([cubic_shifted_bin_average(fine,row,edges,shifts) for row in broadened])


def build(root,group):
    old=np.load(root/'outputs/co_nonlinear_emulator.npz');basis=old['basis']
    systems=[SYSTEMS[0]] if group=='reference' else SYSTEMS[1:]
    system=systems[0]
    fingerprint=hashlib.sha256(json.dumps([asdict(s) for s in systems],sort_keys=True).encode())
    for name in ['scripts/build_favorable_libraries.py','src/xds/favorable_systems.py','src/xds/molecular.py','src/xds/cell_blocking.py']:
        fingerprint.update((root/name).read_bytes())
    fingerprint.update(basis.tobytes());key=fingerprint.hexdigest()[:16]
    folder=root/'outputs/favorable_cache'/key;folder.mkdir(parents=True,exist_ok=True)
    geometries=[]
    for s in systems:
        path=folder/f'{s.name}_geometry.npz'
        if path.exists():g=dict(np.load(path))
        else:
            print('Building geometry',s.name,flush=True);g=geometry(s);np.savez_compressed(path,**g)
        geometries.append(g)
    base=geometries[0];nr=int(base['nr']);nv=len(base['shifts'])
    # Sibling moons share the host atmosphere, full transmission and spectrum.
    kernels=np.concatenate([base['full'].reshape(-1,nr,nv),*[g['modes'] for g in geometries]])
    x=C*np.log(old['wavenumber']/4300);dv=C/1e5
    edges=np.r_[x-dv/2,x[-1]+dv/2];fine=np.arange(edges[0]-60,edges[-1]+60,.25)
    all_shifts=np.r_[base['shifts'][0]+np.arange(-6,0)*.25,base['shifts'],base['shifts'][-1]+np.arange(1,7)*.25]
    scale=(system.rp/(695700*system.star_radius_solar))**2*((1+system.outer_thickness)**2-1)
    lib=np.zeros((5,7,13,len(kernels),basis.shape[1]))
    for i,p_t in enumerate(AXES[0]):
        tau_path=folder/f'tau_{i}.npz'
        if tau_path.exists():stored=np.load(tau_path);tau=stored['tau'];w=stored['weights']
        else:
            tau,w=radial_tau(root,system,base,system.temperature+80*p_t,fine)
            np.savez_compressed(tau_path,tau=tau,weights=w)
        for j,p_x in enumerate(AXES[1]):
            path=folder/f'node_{i}_{j}.npz'
            if path.exists():coeff=np.load(path)['coefficients']
            else:
                local=spectra_from_tau(tau,w,p_x,fine,edges,all_shifts)@basis
                coeff=np.array([scale*kernels.reshape(len(kernels),-1)@local[:,k:k+nv].reshape(-1,basis.shape[1]) for k in range(13)])
                np.savez_compressed(path,coefficients=coeff)
            lib[i,j]=coeff
            print(group,'spectral node',i*7+j+1,'/35',flush=True)
    full=lib[:,:,:,:96].reshape(5,7,13,2,48,basis.shape[1])
    full_library=np.stack([full,np.zeros_like(full)],axis=-2)
    for k,(s,g) in enumerate(zip(systems,geometries)):
        moving=-lib[:,:,:,96+k*160:96+(k+1)*160]
        target=root/f'outputs/favorable_{s.name}.npz'
        np.savez_compressed(target,basis=basis,library=full_library,shadow_library=moving,
            rotation=np.eye(basis.shape[1]),left=g['left'],centers=g['centers'],time=g['time'],
            wavenumber=old['wavenumber'],geometry_file=str(folder/f'{s.name}_geometry.npz'),
            cache_key=key,system=json.dumps(asdict(s)))
        (root/f'docs/favorable_{s.name}_build.json').write_text(json.dumps(dict(cache_key=key,
            diagnostics=s.diagnostics(),radial_cells=nr,radial_gauss_order=4,azimuths=int(g['na']),
            position_samples=len(g['centers']),geometric_modes=160,geometry_error=float(g['geometry_error']),
            spectral_basis='previous 128-column CO basis, requiring new direct checks',
            atmosphere='isothermal spherical hydrostatic g(r), truncated at24 base scale heights at Tmax'),indent=2)+'\n')
    print('COMPLETE',group,key,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--group',choices=['reference','lowg'],required=True)
    build(Path(__file__).resolve().parents[1],parser.parse_args().group)
