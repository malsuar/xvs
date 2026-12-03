"""Disjoint CO bands and physical, conditional multi-arm observing budgets."""
from dataclasses import dataclass, asdict
import numpy as np
from scipy.ndimage import gaussian_filter1d, percentile_filter
from .molecular import C, bin_average
from .observing_contamination import CountBudget, electron_budget


@dataclass(frozen=True)
class Band:
    name: str
    lower: float
    upper: float
    description: str

    def grid(self):
        # Preserve the previous K grid, including its bin centres.
        return self.lower*np.exp((np.arange(int(np.floor(1e5*np.log(self.upper/self.lower))))+.5)/1e5)


BANDS = [Band('K',4250.,4400.,'CO first overtone'),
         Band('M',2050.,2220.,'CO fundamental'),
         Band('H',6000.,6250.,'CO second overtone')]
COVERAGES = {'K': ['K'], 'KM': ['K','M'], 'HKM': ['K','M','H']}


def covered_interp(x, xp, fp):
    if np.min(x)<xp[0] or np.max(x)>xp[-1]:
        raise ValueError('spectral input does not cover requested padded band')
    return np.interp(x,xp,fp)


def observing_templates(root, band, wavenumber):
    sky=np.loadtxt(root/f'data/observing/multiband/sky_{band.name}.csv',delimiter=',',skiprows=1)
    star=np.loadtxt(root/'data/observing/multiband/phoenix.csv',delimiter=',',skiprows=1)
    pivot=4300. if band.name=='K' else np.sqrt(band.lower*band.upper)
    x=C*np.log(wavenumber/pivot);step=float(np.median(np.diff(x)))
    fine=np.arange(x[0]-100,x[-1]+100,.25)
    wave=1e4/(pivot*np.exp(fine/C))
    raw=covered_interp(wave,star[:,0],star[:,1])
    continuum=percentile_filter(raw,percentile=95,size=801,mode='nearest')
    local=np.clip(raw/continuum,.01,1.1)
    velocities=np.arange(-2.,2.00001,.25);z=velocities/2
    kernel=2*.4*np.sqrt(np.maximum(1-z*z,0))+.3*np.pi*(1-z*z)
    kernel/=kernel.sum()
    disk=np.convolve(np.pad(local,(8,8),mode='edge'),kernel,mode='valid')
    edges=np.r_[x-step/2,x[-1]+step/2]
    def observe(y):
        return bin_average(fine,gaussian_filter1d(y,step/np.sqrt(8*np.log(2))/.25,mode='nearest'),edges)
    trans=np.clip(observe(covered_interp(wave*1000,sky[:,0],sky[:,1])),1e-12,1.)
    radiance=observe(covered_interp(wave*1000,sky[:,0],sky[:,2]))
    local=observe(local);disk=observe(disk)
    tau=-np.log(np.clip(trans,1e-6,1))
    nuisance=np.array([tau,np.gradient(tau,x),tau*tau,1-disk,np.gradient(disk,x),np.gradient(np.gradient(disk,x),x)])
    wavelength=1e4/wavenumber;a=14387.76877/5700
    slope=(2.159/wavelength)**3*np.expm1(a/2.159)/np.expm1(a/wavelength)
    return dict(x=x,wavelength=wavelength,transmission=trans,radiance=radiance,
        local=local,disk=disk,tau=tau,nuisance=nuisance,stellar_relative=disk*slope)


def arm_budget(tpl, magnitude=3.):
    """Screen source AND sky/thermal/dark charge before choosing a read mode."""
    unit=electron_budget(tpl['wavelength'],tpl['stellar_relative'],tpl['transmission'],tpl['radiance'],
        CountBudget(k_magnitude=magnitude,live_seconds=1.,reads_per_exposure=1,read_noise_e=12.))
    charge=sum(unit[k] for k in ['source','sky','thermal','dark'])
    peak=float(2*np.max(charge)/8)
    valid=[d for d in [60,45,30,20,15,10,7,5,3,2,1.427] if peak*d<12900]
    if not valid:raise ValueError('no supported linear read mode including backgrounds')
    dit=valid[0];reads=int(270//(dit+2));live=dit*reads
    spec=CountBudget(k_magnitude=magnitude,live_seconds=live,reads_per_exposure=reads,read_noise_e=12.)
    values=electron_budget(tpl['wavelength'],tpl['stellar_relative'],tpl['transmission'],tpl['radiance'],spec)
    keep=(tpl['transmission']>=.3)&(tpl['disk']>=.2)
    if not np.any(keep):raise ValueError('no usable spectral bins')
    return values,dict(**asdict(spec),dit_seconds=dit,peak_e_pixel_read=peak*dit,
        retained_bins=int(keep.sum()),total_bins=len(keep),
        sigma_median_ppm=float(np.median(values['sigma'][keep])*1e6)),keep


def combine_templates(templates):
    """Band-specific nuisance spectra; never differentiate across spectral gaps."""
    lengths=[len(t['x']) for t in templates];edges=np.r_[0,np.cumsum(lengths)]
    nuisance=np.zeros((6*len(templates),edges[-1]))
    for i,t in enumerate(templates):nuisance[6*i:6*(i+1),edges[i]:edges[i+1]]=t['nuisance']
    return nuisance
