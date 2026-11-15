"""Numerical and source-interpolation controls for the fixed mixture."""
import json
from pathlib import Path

import numpy as np

from blind_co_recovery import write_csv
from mixed_species_core import MixtureForward,MixtureState,WaterOpacity,diagnose_fields
from species_screen_core import FourierGeometry
from xds.observing_contamination import time_whiten


def water_controls(root,intervals):
    linear=WaterOpacity(root,'linear');alternative=WaterOpacity(root,'log_inverse_T')
    rows=[]
    for interval in intervals:
        nu=linear.nu[(linear.nu>=1e7/interval['upper_nm'])&(linear.nu<=1e7/interval['lower_nm'])]
        a=linear.evaluate(nu,666.,1e-5);b=alternative.evaluate(nu,666.,1e-5)
        low=linear.evaluate(nu,666.,1e-4)
        record=dict(order=interval['order'],detector=interval['detector'],
            interpolation_relative_l1=float(np.trapz(abs(b-a),nu)/np.trapz(a,nu)),
            low_pressure_relative_l1=float(np.trapz(abs(low-a),nu)/np.trapz(a,nu)))
        for name,source in [('linear',linear),('log_inverse_T',alternative)]:
            truth=source.evaluate(nu,700.,1e-5);estimate=source.evaluate(nu,700.,1e-5,omit=700.)
            record[f'held_out_700K_{name}_relative_l1']=float(np.trapz(abs(estimate-truth),nu)/np.trapz(truth,nu))
        rows.append(record)
    write_csv(root/'docs/mixed_species_water_controls.csv',rows)


def main():
    root=Path(__file__).resolve().parents[1]
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    geometry=FourierGeometry(dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz')))
    model=MixtureForward(root,intervals,geometry);state=MixtureState()
    nominal=model.fields(state);rows=[]
    for name,step,npressure in [('fine_spectral',.125,3),('pressure_nodes',.25,5)]:
        refined=MixtureForward(root,intervals,geometry,step=step,pressure_nodes=npressure)
        other=refined.fields(state);start=0;reference=[];moon=[]
        for base,fine,counts in zip(model.segments,refined.segments,model.counts):
            n=len(base['nu']);keep=base['keep']&fine['keep']
            difference=(other-nominal)[:,:,start:start+n][:,:,keep]/counts['sigma'][keep]
            reference.append(difference[:2].sum(axis=0));moon.append(difference[2:].sum(axis=0));start+=n
        rows.append(dict(test=name,
            reference_noise_norm=float(np.linalg.norm(time_whiten(np.concatenate(reference,axis=1),12))),
            moon_noise_norm=float(np.linalg.norm(time_whiten(np.concatenate(moon,axis=1),12)))))
        print('AUDIT',rows[-1],flush=True)
    usual=diagnose_fields(model,state,model.derivatives(state),'mixed')
    half=diagnose_fields(model,state,model.derivatives(state,scale=.5),'mixed')
    changes=[]
    for a,b in zip(usual,half):
        changes.append(dict(uncertainty=a['uncertainty'],**{
            metric:abs(b[metric]/a[metric]-1) for metric in ['kinematic_norm','depth_orthogonal_norm']}))
    passed=bool(max(max(r['reference_noise_norm'],r['moon_noise_norm']) for r in rows)<.1 and
                max(max(r['kinematic_norm'],r['depth_orthogonal_norm']) for r in changes)<.02)
    report=dict(numerical_gate_passed=passed,scope='666K K2148 K=4 mixed linear-opacity model',
        refinements=rows,halved_derivative_step_relative_changes=changes,
        tolerance='pre-existing 0.1 noise-unit map and 2% derivative-step gates',
        absolute_completeness_passed=False,line_positions_validated=False,new_Monte_Carlo_trials=0)
    (root/'docs/mixed_species_numerical_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    water_controls(root,intervals)
    print(json.dumps(report,indent=2),flush=True)
    if not passed:raise RuntimeError('mixed-species numerical gate failed')


if __name__=='__main__':main()
