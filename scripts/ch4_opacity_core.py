"""Reference-opacity adapters; frozen species-screen integration is unchanged."""
from functools import lru_cache
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from screen_species_information import ScreenForward
from xds.molecular import C


def temperature_mix(temperatures, opacity, temperature, mode='linear', omit=None):
    """Interpolate positive opacity, not a certified physical line-intensity law."""
    temperatures = np.asarray(temperatures)
    if omit is not None:
        keep = temperatures != omit
        temperatures, opacity = temperatures[keep], opacity[:,keep]
    if not temperatures[0] <= temperature <= temperatures[-1]:
        raise ValueError('reference temperature extrapolation is forbidden')
    exact = np.flatnonzero(temperatures == temperature)
    if len(exact):
        return opacity[:,exact[0]].copy()
    i = np.searchsorted(temperatures, temperature)-1
    if mode == 'linear':
        fraction = (temperature-temperatures[i])/np.diff(temperatures)[i]
        return (1-fraction)*opacity[:,i] + fraction*opacity[:,i+1]
    if mode == 'log_inverse_T':
        fraction = (1/temperature-1/temperatures[i])/(1/temperatures[i+1]-1/temperatures[i])
        return np.exp((1-fraction)*np.log(np.maximum(opacity[:,i],1e-99)) +
                      fraction*np.log(np.maximum(opacity[:,i+1],1e-99)))
    raise ValueError('unknown temperature interpolation')


def pressure_mix(pressures, opacity, pressure):
    if pressure < 0 or pressure > pressures[-1]:
        raise ValueError('pressure outside reference domain')
    if pressure <= pressures[0]:
        return opacity[0].copy()
    i = min(np.searchsorted(pressures,pressure)-1,len(pressures)-2)
    fraction = (pressure-pressures[i])/(pressures[i+1]-pressures[i])
    return (1-fraction)*opacity[i]+fraction*opacity[i+1]


class ReferenceOpacity:
    def __init__(self, root, mode='linear'):
        self.mode = mode
        metadata = json.loads((root/'docs/ch4_opacity_reference.json').read_text())
        path = root/metadata['crop']
        if hashlib.sha256(path.read_bytes()).hexdigest() != metadata['crop_sha256']:
            raise RuntimeError('reference opacity checksum changed')
        with np.load(path) as saved:
            self.nu = saved['wavenumber']
            self.pressures = saved['pressure']
            self.temperatures = saved['temperature']
            self.opacity = saved['cross_section']
        self.step = float(C*np.median(np.diff(np.log(self.nu))))
        if not np.allclose(C*np.diff(np.log(self.nu)),self.step,atol=1e-7):
            raise ValueError('reference spectral grid must be logarithmic')

    @lru_cache(maxsize=4)
    def native(self, temperature, micro, omit=None):
        opacity = temperature_mix(self.temperatures,self.opacity,temperature,self.mode,omit)
        if micro < 0:
            raise ValueError('negative microturbulence')
        if micro:
            opacity = gaussian_filter1d(opacity,micro/self.step,axis=-1,mode='nearest',truncate=8.)
        return opacity

    def evaluate(self, nu, temperature, pressure, micro=1., omit=None):
        if nu[0] < self.nu[0] or nu[-1] > self.nu[-1]:
            raise ValueError('reference spectral extrapolation is forbidden')
        curve = pressure_mix(self.pressures,self.native(temperature,micro,omit),pressure)
        return np.interp(nu,self.nu,curve)


class ReferenceForward(ScreenForward):
    def __init__(self,root,intervals,geometry,mode='linear',step=.25,pressure_nodes=3):
        super().__init__(root,'CH4','K2148',intervals,geometry,0.,step,pressure_nodes)
        self.reference = ReferenceOpacity(root,mode)
        self.mode = mode
        fingerprint = hashlib.sha256(self.cache.name.encode())
        for path in [Path(__file__),root/'docs/ch4_opacity_reference.json']:
            fingerprint.update(path.read_bytes())
        fingerprint.update(mode.encode())
        self.cache = root/'outputs/ch4_opacity_cache'/fingerprint.hexdigest()[:16]
        self.cache.mkdir(parents=True,exist_ok=True)

    def fields(self,state):
        temperature,_,_,micro = map(float,state)
        key = hashlib.sha256(np.array(state,dtype=np.float64).tobytes()).hexdigest()[:16]
        if not (self.cache/f'state_{key}.npz').exists():
            pgrid = np.linspace(0,.001,self.pressure_nodes)
            for i,segment in enumerate(self.segments):
                opkey = (i,temperature,micro)
                if opkey not in self.opacity_memory:
                    nu = segment['pivot']*np.exp(segment['fine']/C)
                    sigma = np.array([self.reference.evaluate(nu,temperature,p,micro) for p in pgrid])
                    self.opacity_memory[opkey] = (nu,sigma)
        return super().fields(state)
