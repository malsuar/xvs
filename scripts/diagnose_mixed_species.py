"""Fixed 666 K mixed-opacity comparison, with no recovery/null simulations."""
import argparse
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from blind_co_recovery import write_csv
from ch4_opacity_core import ReferenceForward
from mixed_species_core import MixtureForward,MixtureState,diagnose_fields
from species_screen_core import FourierGeometry


def run(mode):
    root=Path(__file__).resolve().parents[1]
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    geo=FourierGeometry(dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz')))
    model=MixtureForward(root,intervals,geo,mode)
    methane=MixtureState(abundances=(1e-4,0.,0.));mixture=MixtureState()
    original=ReferenceForward(root,intervals,geo,mode)
    old=original.fields([666.,1e-4,0.,1.]);new=model.fields(methane)
    difference=float(np.max(abs(old-new)))
    if difference>1e-12:raise RuntimeError('CH4-only forward operator identity failed')
    rows=[];fields={}
    for case,state in [('CH4_only',methane),('mixed',mixture)]:
        print('DERIVATIVES',mode,case,flush=True)
        derivatives=model.derivatives(state)
        result=diagnose_fields(model,state,derivatives,case);rows.extend(result)
        for r in result:print('MIXED',mode,case,r['uncertainty'],r['depth_orthogonal_norm'],r['atmospheric_rank'],flush=True)
        fields[case]=model.fields(state)
    if mode=='linear':
        isolated=[fields['CH4_only']]
        for abundance in [(0.,5e-4,0.),(0.,0.,1e-4)]:
            isolated.append(model.fields(replace(mixture,abundances=abundance)))
        fields['incorrect_sum_of_saturated_species']=sum(isolated)
    wavelength=np.concatenate([s['wavelength'] for s in model.segments])
    np.savez_compressed(root/f'outputs/mixed_species_nominal_{mode}.npz',
        time=geo.geometry['time'],wavelength=wavelength,**fields)
    write_csv(root/f'docs/mixed_species_diagnostics_{mode}.csv',rows)
    meta=dict(mode=mode,CH4_only_max_absolute_field_difference=difference,new_Monte_Carlo_trials=0,
              new_false_alarm_trials=0,temperature=666.,budget=model.budget)
    (root/f'docs/mixed_species_operator_{mode}.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('COMPLETE',mode,'no Monte Carlo',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--mode',choices=['linear','log_inverse_T'],default='linear')
    run(parser.parse_args().mode)
