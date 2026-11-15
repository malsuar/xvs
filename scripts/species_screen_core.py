"""Local species information, not an emulator or calibrated detection test."""
from dataclasses import dataclass
from pathlib import Path
import io
from functools import lru_cache
import numpy as np
from scipy.special import voigt_profile
from scipy.fft import rfft, irfft, next_fast_len
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d, percentile_filter
from xds.molecular import C, load_co_lines, bin_average
from xds.multiband import covered_interp
from xds.observing_contamination import CountBudget, electron_budget, time_whiten
from xds.nonlinear_atmosphere import temporal_basis


MASSES={'CO':28.,'H2O':18.010565,'CH4':16.0313}
ABUNDANCES={'CO':1e-4,'H2O':5e-4,'CH4':1e-4}


def hitran_table(paths):
    """Read the published HITRAN160 fixed-width schema through NumPy."""
    widths=[2,1,12,10,10,5,5,10,4,8,15,15,15,15,6,12,1,7,7]
    values=[]
    for path in paths:
        raw=Path(path).read_text()
        if any(len(line)!=160 for line in raw.splitlines()):raise ValueError('invalid HITRAN160 record')
        values.append(np.genfromtxt(io.StringIO(raw),delimiter=widths,usecols=(0,1,2,3,5,7,8),ndmin=2))
    a=np.concatenate(values)
    if not np.all(np.isfinite(a)) or np.any(a[:,3]<=0):raise ValueError('invalid measured line parameters')
    return a[np.argsort(a[:,2])]


def rescale_strength(nu,s296,elow,temperature,partition):
    if not partition[0,0]<=temperature<=partition[-1,0]:raise ValueError('temperature outside partition data')
    q=np.interp(temperature,partition[:,0],partition[:,1]);q296=np.interp(296.,partition[:,0],partition[:,1])
    c2=1.438776877
    return s296*q296/q*np.exp(-c2*elow*(1/temperature-1/296.))*np.expm1(-c2*nu/temperature)/np.expm1(-c2*nu/296.)


@lru_cache(maxsize=4)
def measured_catalog(root,species):
    folder=root/'data/screening/raw'
    return hitran_table(sorted(folder.glob(f'{species}_*.par'))),np.loadtxt(folder/f'{species}.pf')


@lru_cache(maxsize=256)
def line_parameters(root,species,temperature,lower,upper):
    if species=='CO':
        s=load_co_lines(root/'data/exomol/CO_Li2015',temperature,lower,upper)
        return s.wavenumber,s.strength,s.gamma_ref,s.temperature_exponent
    a,partition=measured_catalog(root,species)
    a=a[(a[:,2]>=lower)&(a[:,2]<=upper)]
    # Make abundance refer to the primary isotopologue, as in the CO library.
    terrestrial_abundance={'H2O':.997317,'CH4':.98827}[species]
    strength=rescale_strength(a[:,2],a[:,3]/terrestrial_abundance,a[:,5],temperature,partition)
    # Pressure broadening is a declared H2 proxy, NOT the HITRAN air width.
    # At the adopted <=1mbar, thermal/microturbulent broadening dominates.
    return a[:,2],strength,np.full(len(a),.0603),np.full(len(a),.5)


def cross_section(nu,parameters,temperature,pressure,mass,micro=1.,gamma_scale=1.):
    centers,strength,gamma,n=parameters
    speed=np.hypot(np.sqrt(1.380649e-23*temperature/(mass*1.66053906660e-27))/1000,micro)
    width=centers*speed/C;lorentz=gamma*.85*pressure*(296/temperature)**n*gamma_scale
    result=np.zeros_like(nu)
    for center,s,sd,g in zip(centers,strength,width,lorentz):
        cutoff=max(100*sd,100*g);lo,hi=np.searchsorted(nu,[center-cutoff,center+cutoff])
        result[lo:hi]+=s*voigt_profile(nu[lo:hi]-center,sd,g)
    return result


def radial_absorption(nu,opacities,pgrid,system,nr,temperature,abundance):
    nodes,w=np.polynomial.legendre.leggauss(4)
    edges=np.linspace(1,(1+system.outer_thickness)**2,nr+1)
    radii=np.sqrt((edges[:-1,None]+edges[1:,None])/2+np.diff(edges)[:,None]/2*nodes)
    h=system.scale_height*temperature/system.temperature
    result=np.zeros((nr,len(nu)))
    for r,row in enumerate(radii):
        for radius,weight in zip(row,w/2):
            pressure=.001*np.exp(-system.rp/h*(1-1/radius))
            column=pressure*1e5/(1.380649e-23*temperature)/1e6*np.sqrt(2*np.pi*radius*system.rp*1e5*h*radius**2*1e5)
            index=int(np.clip(np.searchsorted(pgrid,pressure)-1,0,len(pgrid)-2))
            fraction=(pressure-pgrid[index])/(pgrid[index+1]-pgrid[index])
            opacity=(1-fraction)*opacities[index]+fraction*opacities[index+1]
            result[r]+=-weight*np.expm1(-abundance*column*opacity)
    return result


class FourierGeometry:
    """Exact integer-shift convolution on the chosen velocity histogram grid."""
    def __init__(self,geometry,rtol=1e-14):
        self.geometry=geometry;nr=int(geometry['nr']);nv=len(geometry['shifts'])
        self.shape=(4,len(geometry['time']))
        a=np.concatenate([geometry['full'].reshape(2*len(geometry['time']),nr,nv),
                          geometry['missing'].reshape(2*len(geometry['time']),nr,nv)])
        u,s,vh=np.linalg.svd(a.reshape(len(a),-1),full_matrices=False)
        rank=int(np.searchsorted(np.cumsum(s*s),(s*s).sum()*(1-rtol))+1)
        self.left=u[:,:rank];self.modes=(s[:rank,None]*vh[:rank]).reshape(rank,nr,nv)
        self.tail=float((s[rank:]**2).sum()/(s*s).sum());self.cache={}

    def evaluate(self,profiles,step):
        shifts=self.geometry['shifts']/step
        if not np.allclose(shifts,np.rint(shifts)):raise ValueError('histogram shifts must be multiples of fine step')
        indices=np.rint(shifts-shifts[0]).astype(int);length=indices[-1]+1
        n=profiles.shape[-1];nf=next_fast_len(n+length-1);key=(nf,step)
        if key not in self.cache:
            if len(self.cache)>1:self.cache.clear()
            kernel=np.zeros((*self.modes.shape[:2],length));kernel[:,:,indices]=self.modes
            self.cache[key]=rfft(kernel,nf,axis=-1)
        values=np.einsum('mrk,rk->mk',self.cache[key],rfft(profiles,nf,axis=-1),optimize=True)
        start=int(round(-shifts[0]))
        return irfft(values,nf,axis=-1)[:,start:start+n]


@lru_cache(maxsize=2)
def observing_inputs(root,band):
    folder=root/'data/screening/raw'
    sky=np.loadtxt(folder/f'sky_{band}.csv',delimiter=',',skiprows=1)
    old=np.loadtxt(root/'data/observing/multiband/phoenix.csv',delimiter=',',skiprows=1)
    extra=np.loadtxt(folder/'phoenix_short_H.csv',delimiter=',',skiprows=1)
    return sky,np.concatenate([extra,old])


def observer_segment(root,interval,resolving_power=80000.,offset=0.,step=.25):
    low=1e7/interval['upper_nm'];high=1e7/interval['lower_nm'];pivot=np.sqrt(low*high)
    n=int(np.floor(resolving_power*np.log(high/low)))
    nu=low*np.exp((np.arange(n)+.5)/resolving_power)
    x=C*np.log(nu/pivot);dv=C/resolving_power
    edges=np.r_[x-dv/2,x[-1]+dv/2];fine=np.arange(edges[0]-160,edges[-1]+160,step)
    wave=1e4/(pivot*np.exp(fine/C))
    sky,star=observing_inputs(root,'H' if interval['lower_nm']<1800 else 'K')
    raw=covered_interp(wave*np.exp(offset/C),star[:,0],star[:,1])
    continuum=percentile_filter(raw,95,size=(int(round(200/step))//2*2+1),mode='nearest')
    local=np.clip(raw/continuum,.01,1.1)
    z=np.arange(-2,2.0001,step)/2
    kernel=2*.4*np.sqrt(np.maximum(1-z*z,0))+.3*np.pi*(1-z*z);kernel/=kernel.sum()
    pad=len(z)//2;disk=np.convolve(np.pad(local,(pad,pad),mode='edge'),kernel,mode='valid')
    trans=covered_interp(wave*1000,sky[:,0],sky[:,1]);radiance=covered_interp(wave*1000,sky[:,0],sky[:,2])
    a=14387.76877/5700;slope=(2.159/wave)**3*np.expm1(a/2.159)/np.expm1(a/wave)
    source=disk*slope*trans
    def observe(a):return bin_average(fine,gaussian_filter1d(a,dv/np.sqrt(8*np.log(2))/step,axis=-1,mode='nearest',truncate=8.),edges)
    baseline=np.maximum(observe(source),1e-30);trans_observed=np.clip(observe(trans),1e-12,1.)
    disk_observed=observe(disk);tau=-np.log(trans_observed)
    nuisance=np.array([tau,np.gradient(tau,x),tau*tau,1-disk_observed,
        np.gradient(disk_observed,x),np.gradient(np.gradient(disk_observed,x),x),np.ones(n),(x-x.mean())/np.ptp(x)])
    keep=(trans_observed>=.3)&(disk_observed>=.2)
    return dict(nu=nu,pivot=pivot,x=x,fine=fine,edges=edges,source=source,baseline=baseline,
        wavelength=1e4/nu,stellar_relative=baseline/trans_observed,transmission=trans_observed,
        radiance=observe(radiance),keep=keep,nuisance=nuisance,step=step,R=resolving_power)


def setting_budget(segments,magnitude):
    unit=[]
    for s in segments:
        b=CountBudget(k_magnitude=magnitude,resolving_power=s['R'],pixels_per_bin=10,live_seconds=1.,reads_per_exposure=1,read_noise_e=12.)
        unit.append(electron_budget(s['wavelength'],s['stellar_relative'],s['transmission'],s['radiance'],b))
    peak=max(float(2*np.max(sum(c[k] for k in ['source','sky','thermal','dark']))/10) for c in unit)
    valid=[d for d in [60,45,30,20,15,10,7,5,3,2,1.427] if peak*d<12900]
    if not valid:return None,dict(valid=False,magnitude=magnitude,peak_e_at_min_DIT=peak*1.427)
    dit=valid[0];reads=int(270//(dit+2));live=dit*reads;counts=[]
    for s in segments:
        b=CountBudget(k_magnitude=magnitude,resolving_power=s['R'],pixels_per_bin=10,live_seconds=live,reads_per_exposure=reads,read_noise_e=12.)
        counts.append(electron_budget(s['wavelength'],s['stellar_relative'],s['transmission'],s['radiance'],b))
    sigmas=np.concatenate([c['sigma'][s['keep']] for c,s in zip(counts,segments)])
    return counts,dict(valid=True,magnitude=magnitude,dit=dit,reads=reads,live_seconds=live,
        peak_e_pixel_read=peak*dit,pixels_per_bin=10,sigma_median_ppm=float(np.median(sigmas)*1e6))


def orthogonal_basis(design,rtol=1e-8):
    norms=np.linalg.norm(design,axis=0);keep=norms>1e-30
    if not np.any(keep):return np.zeros((len(design),0)),np.array([])
    u,s,_=np.linalg.svd(design[:,keep]/norms[keep],full_matrices=False)
    active=s>s[0]*rtol
    return u[:,active],s


def local_information(signal,derivatives,reference,time,n_controls=5):
    """Inputs already count-whitened and protected against fixed spectra."""
    def evaluate(signal,jac):
        y=time_whiten(signal,12).ravel();j=time_whiten(jac,12).reshape(len(y),-1)
        u,s=orthogonal_basis(j);remaining=y-u@(u.T@y)
        return float(np.linalg.norm(remaining)),u.shape[1]
    b=temporal_basis(time,n_controls)
    columns=[]
    for g in range(2):
        for derivative in derivatives:
            columns.extend(derivative[g]*b[:,k,None] for k in range(n_controls))
    jac=np.stack(columns,axis=-1)
    norm,rank=evaluate(signal,jac)
    depth=reference.mean(axis=0);depth/=max(np.linalg.norm(depth),1e-30)
    y=signal-(signal@depth)[:,None]*depth
    j=jac-np.einsum('tvp,v->tp',jac,depth)[:,None,:]*depth[None,:,None]
    after_depth,depth_rank=evaluate(y,j)
    return dict(protected_norm=float(np.linalg.norm(time_whiten(signal,12))),kinematic_norm=norm,
        depth_orthogonal_norm=after_depth,atmospheric_rank=rank,depth_projected_rank=depth_rank)
