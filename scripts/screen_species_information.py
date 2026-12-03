"""Known-orbit local screening; deliberately launches no recovery trials."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from species_screen_core import (ABUNDANCES,MASSES,FourierGeometry,line_parameters,
    cross_section,radial_absorption,observer_segment,setting_budget,orthogonal_basis,local_information)
from validate_favorable_libraries import direct_geometry
from xds.favorable_systems import SYSTEMS
from xds.molecular import C,bin_average
from blind_co_recovery import write_csv


SYSTEM=SYSTEMS[-1]


class ScreenForward:
    def __init__(self,root,species,setting,intervals,geometry,offset,step=.25,pressure_nodes=3):
        self.root=root;self.species=species;self.setting=setting;self.intervals=intervals
        self.geometry=geometry;self.offset=offset;self.step=step;self.pressure_nodes=pressure_nodes
        self.segments=[observer_segment(root,i,offset=offset,step=step) for i in intervals]
        self.counts,self.budget=setting_budget(self.segments,4.)
        if not self.budget['valid']:raise ValueError('K=4 comparison is not linear')
        self.bright_budget=setting_budget(self.segments,3.)[1]
        self.projectors=[]
        for segment,counts in zip(self.segments,self.counts):
            keep=segment['keep'];sigma=counts['sigma'][keep]
            u,_=orthogonal_basis(segment['nuisance'][:,keep].T/sigma[:,None])
            self.projectors.append(u)
        h=hashlib.sha256()
        for p in [Path(__file__),root/'scripts/species_screen_core.py',root/'data/screening/crires_coverage.json',
            root/'docs/species_screen_inputs.json',root/'src/xds/molecular.py',root/'src/xds/favorable_systems.py']:
            h.update(p.read_bytes())
        h.update(np.ascontiguousarray(geometry.modes).tobytes())
        h.update(json.dumps(dict(species=species,setting=setting,offset=offset,step=step,pressure_nodes=pressure_nodes)).encode())
        self.cache=root/'outputs/species_screen_cache'/h.hexdigest()[:16];self.cache.mkdir(parents=True,exist_ok=True)
        self.opacity_memory={}

    def fields(self,state):
        temperature,abundance,wind,micro=map(float,state)
        key=hashlib.sha256(np.array(state,dtype=np.float64).tobytes()).hexdigest()[:16]
        path=self.cache/f'state_{key}.npz'
        if path.exists():return np.load(path)['fields']
        fields=[];nr=self.geometry.modes.shape[1]
        scale=(SYSTEM.rp/695700)**2*((1+SYSTEM.outer_thickness)**2-1)
        for si,s in enumerate(self.segments):
            pgrid=np.linspace(0,.001,self.pressure_nodes)
            opkey=(si,temperature,micro)
            if opkey not in self.opacity_memory:
                fine_nu=s['pivot']*np.exp(s['fine']/C)
                parameters=line_parameters(self.root,self.species,temperature,float(fine_nu[0]-5),float(fine_nu[-1]+5))
                opacities=np.array([cross_section(fine_nu,parameters,temperature,p,MASSES[self.species],micro) for p in pgrid])
                self.opacity_memory[opkey]=(fine_nu,opacities)
            fine_nu,opacities=self.opacity_memory[opkey]
            absorption=radial_absorption(fine_nu,opacities,pgrid,SYSTEM,nr,temperature,abundance)
            shifted=CubicSpline(s['fine'],absorption,axis=-1,extrapolate=False)(s['fine']-self.offset-wind)
            shifted=np.nan_to_num(shifted,nan=0.)
            modes=self.geometry.evaluate(shifted,self.step)
            weighted=gaussian_filter1d(modes*s['source'],C/s['R']/np.sqrt(8*np.log(2))/self.step,
                axis=-1,mode='constant',truncate=8.)
            observed=bin_average(s['fine'],weighted,s['edges'])/s['baseline']
            values=(self.geometry.left@observed).reshape(4,48,-1)*scale
            fields.append(values)
        result=np.concatenate(fields,axis=-1)
        np.savez_compressed(path,fields=result)
        # Opacity grids are small per chip but retaining every T/width is wasteful.
        if len(self.opacity_memory)>len(self.segments)*4:self.opacity_memory.clear()
        return result

    def protect(self,fields,subset=None):
        result=[];start=0
        for s,c,u in zip(self.segments,self.counts,self.projectors):
            n=len(s['nu']);keep=s['keep'].copy()
            if subset is not None:keep&=(s['wavelength']>=subset[0])&(s['wavelength']<=subset[1])
            if np.any(keep):
                if subset is not None:u,_=orthogonal_basis(s['nuisance'][:,keep].T/c['sigma'][keep,None])
                value=fields[...,start:start+n][...,keep]/c['sigma'][keep]
                result.append(value-(value@u)@u.T)
            start+=n
        if not result:raise ValueError('no observed bins in requested subset')
        return np.concatenate(result,axis=-1)

    def diagnose(self,factor=1.,temperature=640.,difference_scale=1.,subset=None):
        base=np.array([temperature,ABUNDANCES[self.species]*factor,0.,1.])
        nominal=self.fields(base);derivatives=[]
        for i,h in enumerate([5.,.05,.05,.05]):
            h*=difference_scale;plus=base.copy();minus=base.copy()
            if i==1:plus[i]*=np.exp(h);minus[i]*=np.exp(-h)
            else:plus[i]+=h;minus[i]-=h
            derivatives.append(self.protect((self.fields(plus)-self.fields(minus))/(2*h),subset)[:2])
        protected=self.protect(nominal,subset)
        signal=-np.sum(protected[2:],axis=0);reference=np.sum(protected[:2],axis=0)
        result=local_information(signal,derivatives,reference,self.geometry.geometry['time'])
        moon=-np.sum(nominal[2:],axis=0)
        keep=np.concatenate([s['keep'] for s in self.segments])
        result.update(species=self.species,setting=self.setting,offset_km_s=self.offset,
            window='full_setting',
            temperature=temperature,abundance_factor=factor,abundance=base[1],retained_bins=signal.shape[1],
            cache_key=self.cache.name,
            all_bin_normalized_peak_ppm=float(np.max(abs(moon))*1e6),retained_peak_ppm=float(np.max(abs(moon[:,keep]))*1e6),
            **self.budget)
        return result


def run(args):
    root=Path(__file__).resolve().parents[1]
    coverage=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']
    folder=root/'outputs/species_screen_cache';folder.mkdir(exist_ok=True)
    geo_path=root/'outputs/multiband_cache/validation/geometry.npz'
    if not geo_path.exists():
        geo=direct_geometry(SYSTEM,(np.arange(48)+.5)/12-2);np.savez_compressed(geo_path,**geo)
    geo=dict(np.load(geo_path));geometry=FourierGeometry(geo)
    rows=[];budgets=[]
    for setting in ([args.setting] if args.setting else coverage):
        for species in ([args.species] if args.species else ABUNDANCES):
            for offset in ([0.] if args.baseline_only else [0.,-30.,30.]):
                model=ScreenForward(root,species,setting,coverage[setting]['intervals'],geometry,offset)
                budgets.append(dict(setting=setting,species=species,offset=offset,**model.bright_budget))
                cases=[(640.,1.)]
                if not args.baseline_only and offset==0:cases += [(640.,1/3),(640.,3.),(560.,1.),(720.,1.)]
                for temperature,factor in cases:
                    row=model.diagnose(factor,temperature);rows.append(row)
                    print('SCREEN',setting,species,offset,temperature,factor,row['protected_norm'],row['kinematic_norm'],row['depth_orthogonal_norm'],flush=True)
                if species=='CO' and setting=='H1567' and offset==0:
                    narrow=model.diagnose(subset=(1.55,1.58));narrow['window']='CO_head_1p55_1p58'
                    rows.append(narrow)
    tag='_'.join(filter(None,[args.setting,args.species,'baseline' if args.baseline_only else 'grid']))
    write_csv(root/f'docs/species_screen_{tag}.csv',rows)
    (root/f'docs/species_screen_{tag}_budgets.json').write_text(json.dumps(budgets,indent=2)+'\n')
    print('COMPLETE',tag,len(rows),'local screens; NO MONTE CARLO',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--setting',choices=['H1567','K2148'])
    parser.add_argument('--species',choices=list(ABUNDANCES));parser.add_argument('--baseline-only',action='store_true')
    run(parser.parse_args())
