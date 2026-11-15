"""Mixed opacity before saturation; independent local abundance controls."""
from dataclasses import asdict,dataclass,replace
from functools import lru_cache
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from ch4_opacity_core import ReferenceOpacity
from screen_species_information import ScreenForward
from species_screen_core import line_parameters,cross_section,MASSES,local_information
from xds.molecular import C


SPECIES=('CH4','H2O','CO')
BASE_ABUNDANCES=(1e-4,5e-4,1e-4)


@dataclass(frozen=True)
class MixtureState:
    temperature:float=666.
    abundances:tuple=BASE_ABUNDANCES
    wind:float=0.
    micro:float=1.
    wind_contrasts:tuple=(0.,0.)
    width_contrasts:tuple=(0.,0.)


def sum_opacity(cross_sections,abundances):
    cross_sections=np.asarray(cross_sections);abundances=np.asarray(abundances)
    if cross_sections.shape[0]!=len(abundances) or not np.all(np.isfinite(abundances)) or np.any(abundances<0):
        raise ValueError('invalid species abundances')
    if not np.all(np.isfinite(cross_sections)) or np.any(cross_sections<0):
        raise ValueError('invalid molecular opacity')
    return np.tensordot(abundances,cross_sections,axes=(0,0))


class WaterOpacity(ReferenceOpacity):
    def __init__(self,root,mode='linear'):
        self.mode=mode
        metadata=json.loads((root/'docs/mixed_species_water_reference.json').read_text())
        path=root/metadata['crop']
        if hashlib.sha256(path.read_bytes()).hexdigest()!=metadata['crop_sha256']:
            raise RuntimeError('warm-water crop differs from provenance')
        with np.load(path) as saved:
            self.nu=saved['wavenumber'];self.pressures=saved['pressure']
            self.temperatures=saved['temperature'];self.opacity=saved['cross_section']
        self.step=float(C*np.median(np.diff(np.log(self.nu))))
        if not np.allclose(C*np.diff(np.log(self.nu)),self.step,atol=1e-7):
            raise ValueError('water spectral grid is not logarithmic')


class MixtureForward(ScreenForward):
    def __init__(self,root,intervals,geometry,mode='linear',step=.25,pressure_nodes=3):
        super().__init__(root,'CH4','K2148',intervals,geometry,0.,step,pressure_nodes)
        self.mode=mode
        self.sources={'CH4':ReferenceOpacity(root,mode),'H2O':WaterOpacity(root,mode)}
        h=hashlib.sha256(self.cache.name.encode())
        for path in [Path(__file__),root/'scripts/ch4_opacity_core.py',
                     root/'docs/ch4_opacity_reference.json',root/'docs/mixed_species_water_reference.json']:
            h.update(path.read_bytes())
        h.update(mode.encode())
        self.cache=root/'outputs/mixed_species_cache'/h.hexdigest()[:16]
        self.cache.mkdir(parents=True,exist_ok=True)

    @lru_cache(maxsize=4)
    def co_parameters(self,temperature):
        return line_parameters(self.root,'CO',temperature,3990.,5160.)

    @lru_cache(maxsize=144)
    def component(self,index,species,temperature,micro):
        s=self.segments[index];nu=s['pivot']*np.exp(s['fine']/C)
        pgrid=np.linspace(0,.001,self.pressure_nodes)
        if species in self.sources:
            return np.array([self.sources[species].evaluate(nu,temperature,p,micro) for p in pgrid])
        parameters=self.co_parameters(temperature)
        keep=(parameters[0]>=nu[0]-5)&(parameters[0]<=nu[-1]+5)
        parameters=tuple(a[keep] for a in parameters)
        return np.array([cross_section(nu,parameters,temperature,p,MASSES['CO'],micro) for p in pgrid])

    def fields(self,state):
        if state.micro<=0 or any(state.micro+x<=0 for x in state.width_contrasts):
            raise ValueError('non-positive molecular width')
        if len(state.abundances)!=3 or any(not np.isfinite(x) or x<0 for x in state.abundances):
            raise ValueError('invalid mixture composition')
        key=hashlib.sha256(json.dumps(asdict(state),sort_keys=True).encode()).hexdigest()[:16]
        parent=self.cache;folder=parent/key;folder.mkdir(exist_ok=True)
        delegated=[state.temperature,1.,state.wind,state.micro]
        native_key=hashlib.sha256(np.array(delegated,dtype=np.float64).tobytes()).hexdigest()[:16]
        if not (folder/f'state_{native_key}.npz').exists():
            self.opacity_memory={}
            relative_winds=(0.,)+state.wind_contrasts
            relative_widths=(0.,)+state.width_contrasts
            for i,s in enumerate(self.segments):
                opacities=[]
                for species,x,wind,width in zip(SPECIES,state.abundances,relative_winds,relative_widths):
                    if x==0:
                        opacities.append(np.zeros((self.pressure_nodes,len(s['fine']))));continue
                    sigma=self.component(i,species,state.temperature,state.micro+width)
                    if wind:
                        sigma=CubicSpline(s['fine'],sigma,axis=-1,extrapolate=False)(s['fine']-wind)
                        sigma=np.maximum(np.nan_to_num(sigma,nan=0.),0.)
                    opacities.append(sigma)
                nu=s['pivot']*np.exp(s['fine']/C)
                self.opacity_memory[(i,state.temperature,state.micro)]=(nu,sum_opacity(opacities,state.abundances))
        # Delegate the unchanged saturation/geometry/LSF/noise operator, with unit
        # abundance because the physical abundances are already in the opacity sum.
        self.cache=folder
        try:return super().fields(delegated)
        finally:self.cache=parent

    def derivatives(self,state,extended=True,scale=1.):
        result={}
        specifications=[('temperature',5.),('wind',.05),('micro',.05)]
        specifications += [(f'ln_{species}',.05) for species,x in zip(SPECIES,state.abundances) if x>0]
        if extended:
            specifications += [(f'{kind}_{species}',.05) for kind in ['wind_contrast','width_contrast']
                               for species,x in zip(SPECIES[1:],state.abundances[1:]) if x>0]
        for name,h in specifications:
            h*=scale
            if name in ['temperature','wind','micro']:
                plus=replace(state,**{name:getattr(state,name)+h})
                minus=replace(state,**{name:getattr(state,name)-h})
            elif name.startswith('ln_'):
                i=SPECIES.index(name[3:]);a=list(state.abundances);b=a.copy()
                a[i]*=np.exp(h);b[i]*=np.exp(-h)
                plus=replace(state,abundances=tuple(a));minus=replace(state,abundances=tuple(b))
            else:
                kind='wind_contrasts' if name.startswith('wind_') else 'width_contrasts'
                i=SPECIES[1:].index(name.rsplit('_',1)[1]);a=list(getattr(state,kind));b=a.copy()
                a[i]+=h;b[i]-=h
                plus=replace(state,**{kind:tuple(a)});minus=replace(state,**{kind:tuple(b)})
            result[name]=self.protect((self.fields(plus)-self.fields(minus))/(2*h))[:2]
        return result


def uncertainty_groups(derivatives):
    shared=[derivatives[k] for k in ['temperature','wind','micro']]
    abundances=[v for k,v in derivatives.items() if k.startswith('ln_')]
    groups={'linked_composition':shared+[sum(abundances)],'independent_abundances':shared+abundances}
    contrasts=[v for k,v in derivatives.items() if '_contrast_' in k]
    if contrasts:groups['tracer_contrasts']=groups['independent_abundances']+contrasts
    return groups


def diagnose_fields(model,state,derivatives,case):
    nominal=model.fields(state);protected=model.protect(nominal)
    signal=-protected[2:].sum(axis=0);reference=protected[:2].sum(axis=0)
    rows=[]
    for label,group in uncertainty_groups(derivatives).items():
        if case=='CH4_only' and label=='linked_composition':continue
        row=local_information(signal,group,reference,model.geometry.geometry['time'])
        row.update(case=case,uncertainty=label,mode=model.mode,temperature=state.temperature,
            CH4=state.abundances[0],H2O=state.abundances[1],CO=state.abundances[2],
            requested_columns=2*5*len(group),retained_bins=signal.shape[1],cache_key=model.cache.name,
            peak_deficit_ppm=float(np.max(abs(nominal[2:].sum(axis=0)))*1e6),**model.budget)
        rows.append(row)
    return rows
