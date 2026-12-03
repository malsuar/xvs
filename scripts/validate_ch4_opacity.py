"""Matched-temperature opacity comparisons and fixed-orbit local diagnostics."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from blind_co_recovery import write_csv
from ch4_opacity_core import ReferenceForward,ReferenceOpacity
from screen_species_information import ScreenForward
from species_screen_core import FourierGeometry,line_parameters,cross_section,MASSES,local_information
from xds.molecular import C
from xds.observing_contamination import time_whiten


def spectral_comparison(root,intervals):
    ref = ReferenceOpacity(root)
    rows=[];curves=[]
    for temperature in [493.,666.,900.]:
        for pressure in [1e-6,.001]:
            for interval in intervals:
                lower,upper = 1e7/interval['upper_nm'],1e7/interval['lower_nm']
                nu = ref.nu[(ref.nu>=lower)&(ref.nu<=upper)]
                parameters = line_parameters(root,'CH4',temperature,float(nu[0]-5),float(nu[-1]+5))
                old = cross_section(nu,parameters,temperature,pressure,MASSES['CH4'],1.)
                new = ref.evaluate(nu,temperature,pressure)
                integrated_old=float(np.trapz(old,nu));integrated_new=float(np.trapz(new,nu))
                extra=float(np.trapz(np.maximum(new-old,0),nu))
                rows.append(dict(temperature=temperature,pressure=pressure,order=interval['order'],
                    detector=interval['detector'],lower_nm=interval['lower_nm'],upper_nm=interval['upper_nm'],
                    hitran_integral=integrated_old,reference_integral=integrated_new,
                    ratio=integrated_new/max(integrated_old,1e-99),
                    positive_reference_excess_fraction=extra/max(integrated_new,1e-99),
                    net_deficit_fraction=1-integrated_old/max(integrated_new,1e-99)))
                if temperature==666. and pressure==1e-6:
                    curves.append((nu,old,new))
            print('OPACITY',temperature,pressure,flush=True)
    write_csv(root/'docs/ch4_opacity_by_detector.csv',rows)
    saved={}
    for i,(nu,old,new) in enumerate(curves):
        saved.update({f'nu_{i}':nu,f'hitran_{i}':old,f'reference_{i}':new})
    np.savez_compressed(root/'outputs/ch4_opacity_spectra.npz',**saved)
    controls=[]
    for mode in ['linear','log_inverse_T']:
        source=ReferenceOpacity(root,mode)
        for interval in intervals:
            lower,upper=1e7/interval['upper_nm'],1e7/interval['lower_nm']
            nu=source.nu[(source.nu>=lower)&(source.nu<=upper)]
            truth=source.evaluate(nu,666.,1e-6)
            estimate=source.evaluate(nu,666.,1e-6,omit=666.)
            low=source.evaluate(nu,666.,1e-5)
            controls.append(dict(mode=mode,order=interval['order'],detector=interval['detector'],
                omitted_node_relative_l1=float(np.trapz(abs(estimate-truth),nu)/np.trapz(truth,nu)),
                omitted_node_integral_ratio=float(np.trapz(estimate,nu)/np.trapz(truth,nu)),
                low_pressure_relative_l1=float(np.trapz(abs(low-truth),nu)/np.trapz(truth,nu))))
    write_csv(root/'docs/ch4_opacity_interpolation_controls.csv',controls)


def forward_comparison(root,intervals):
    geometry=FourierGeometry(dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz')))
    rows=[]
    old=ScreenForward(root,'CH4','K2148',intervals,geometry,0.)
    for temperature in [640.,666.]:
        row=old.diagnose(temperature=temperature)
        row.update(opacity='HITRAN',interpolation='line_strength',diagnostic='own_local_atmosphere')
        rows.append(row)
        print('LOCAL HITRAN',temperature,row['depth_orthogonal_norm'],flush=True)
    for mode in ['linear','log_inverse_T']:
        model=ReferenceForward(root,intervals,geometry,mode)
        for temperature in [640.,666.]:
            row=model.diagnose(temperature=temperature)
            row.update(opacity='Hargreaves_pRT',interpolation=mode,diagnostic='own_local_atmosphere')
            rows.append(row)
            print('LOCAL REFERENCE',mode,temperature,row['depth_orthogonal_norm'],flush=True)
    write_csv(root/'docs/ch4_opacity_local_information.csv',rows)


def common_controls(root,intervals):
    geometry=FourierGeometry(dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz')))
    old=ScreenForward(root,'CH4','K2148',intervals,geometry,0.)
    models=[('HITRAN','line_strength',old)]
    models += [('Hargreaves_pRT',m,ReferenceForward(root,intervals,geometry,m))
               for m in ['linear','log_inverse_T']]
    rows=[]
    for temperature in [640.,666.]:
        base=np.array([temperature,1e-4,0.,1.]);derivatives=[]
        for i,h in enumerate([5.,.05,.05,.05]):
            plus=base.copy();minus=base.copy()
            if i==1:plus[i]*=np.exp(h);minus[i]*=np.exp(-h)
            else:plus[i]+=h;minus[i]-=h
            derivatives.append(old.protect((old.fields(plus)-old.fields(minus))/(2*h))[:2])
        reference=old.protect(old.fields(base))
        old_signal=-reference[2:].sum(axis=0)
        y=time_whiten(old_signal,12).ravel()
        for name,mode,model in models:
            fields=old.protect(model.fields(base))
            signal=-fields[2:].sum(axis=0)
            information=local_information(signal,derivatives,reference[:2].sum(axis=0),geometry.geometry['time'])
            other=time_whiten(signal,12).ravel()
            information.update(opacity=name,interpolation=mode,temperature=temperature,
                protected_cosine_with_HITRAN=float(y@other/np.linalg.norm(y)/np.linalg.norm(other)),
                diagnostic='same_HITRAN_Jacobian_and_depth_for_all_opacities')
            rows.append(information)
    write_csv(root/'docs/ch4_opacity_common_controls.csv',rows)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--part',choices=['spectral','forward','controls','all'],default='all')
    args=parser.parse_args()
    root=Path(__file__).resolve().parents[1]
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    if args.part in ['spectral','all']:spectral_comparison(root,intervals)
    if args.part in ['forward','all']:forward_comparison(root,intervals)
    if args.part in ['controls','all']:common_controls(root,intervals)


if __name__=='__main__':
    main()
