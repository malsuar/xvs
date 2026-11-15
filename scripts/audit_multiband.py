"""Actual-library checks of joint assembly and algebraic observing acceleration."""
import json
from pathlib import Path
import time
import numpy as np
from multiband_common import assemble, SYSTEM
from multiband_recovery import setup
from build_favorable_libraries import AXES
from xds.favorable_systems import SystemShadow, SystemBank
from xds.observing_contamination import ObservedCOModel, time_whiten
from xds.orbit_search import fit_null


def main():
    root=Path(__file__).resolve().parents[1];a=assemble(root,'HKM')
    q,transform,new,fast=setup(a);old=ObservedCOModel(a['model'],transform)
    rng=np.random.default_rng(63185);comparisons=[]
    for index,p in enumerate([np.zeros(30),rng.uniform(-.7,.7,30),np.ones(30)*.99]):
        start=time.monotonic();expected=old.evaluate(p,0.);old_seconds=time.monotonic()-start
        start=time.monotonic();actual=new.evaluate(p,0.);new_seconds=time.monotonic()-start
        comparisons.append(dict(test=index,maximum_absolute_error=max(float(np.max(abs(x-y))) for x,y in zip(actual,expected)),
            original_seconds=old_seconds,pretransformed_seconds=new_seconds))
    errors=[]
    for index,p in enumerate([np.zeros((2,48,3)),rng.uniform(-.7,.7,(2,48,3))]):
        parts=[]
        for s in a['saved']:
            shadow=SystemShadow(AXES,s['shadow_library'],s['left'],s['centers'],s['rotation'],SYSTEM)
            parts.append(shadow.signal(p,float(SYSTEM.period(3)),SYSTEM.phase_contact(),new.time,order=16))
        expected=np.concatenate(parts,axis=-1)
        actual=a['shadow'].signal(p,float(SYSTEM.period(3)),SYSTEM.phase_contact(),new.time,order=16)
        difference=time_whiten(((actual-expected)@a['basis'].T)[:,a['keep']]/a['sigma'][a['keep']],12)
        errors.append(dict(test=index,noise_weighted_difference=float(np.linalg.norm(difference))))
    null=fit_null(new,np.zeros((48,transform.shape[1])),1.)
    null['residual']=rng.normal(size=null['residual'].shape)
    condition=fast.conditional(null,1.)
    start=time.monotonic();fs,ff=fast.score_grid(condition);fast_seconds=time.monotonic()-start
    base=SystemBank(fast.shadow,new.time,geometry=fast)
    start=time.monotonic();bs,bf=base.score_grid(condition);base_seconds=time.monotonic()-start
    score_error=float(np.max(abs(fs-bs)));fraction_error=float(np.max(abs(ff-bf)))
    passed=(max(c['maximum_absolute_error'] for c in comparisons)<2e-10 and
        max(e['noise_weighted_difference'] for e in errors)<.01 and score_error<1e-8 and fraction_error<1e-8)
    report=dict(passed=bool(passed),predictions_and_jacobians=comparisons,joint_shadow=errors,
        score_maximum_absolute_error=score_error,blocking_maximum_absolute_error=fraction_error,
        n_templates=fast.n_templates,fast_score_seconds=fast_seconds,original_score_seconds=base_seconds)
    (root/'docs/multiband_algorithm_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)
    if not passed:raise RuntimeError('joint algorithm validation failed')


if __name__=='__main__':main()
