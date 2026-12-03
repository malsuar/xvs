"""Numerical controls for the public hot-opacity adapter, not completeness tests."""
import json
from pathlib import Path

import numpy as np

from ch4_opacity_core import ReferenceForward
from species_screen_core import FourierGeometry
from xds.observing_contamination import time_whiten


def main():
    root=Path(__file__).resolve().parents[1]
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    geo=FourierGeometry(dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz')))
    model=ReferenceForward(root,intervals,geo)
    state=[640.,1e-4,0.,1.]
    nominal=model.fields(state);rows=[]
    for name,step,npressure in [('fine_spectral',.125,3),('pressure_nodes',.25,5)]:
        other_model=ReferenceForward(root,intervals,geo,step=step,pressure_nodes=npressure)
        other=other_model.fields(state)
        start=0;full=[];moon=[]
        for base,refined,counts in zip(model.segments,other_model.segments,model.counts):
            n=len(base['nu']);keep=base['keep']&refined['keep']
            difference=(other-nominal)[:,:,start:start+n][:,:,keep]/counts['sigma'][keep]
            full.append(difference[:2].sum(axis=0));moon.append(difference[2:].sum(axis=0));start+=n
        rows.append(dict(test=name,
            reference_noise_norm=float(np.linalg.norm(time_whiten(np.concatenate(full,axis=1),12))),
            moon_noise_norm=float(np.linalg.norm(time_whiten(np.concatenate(moon,axis=1),12)))))
    nominal_info=model.diagnose();half=model.diagnose(difference_scale=.5)
    derivative={k:abs(half[k]/nominal_info[k]-1) for k in ['kinematic_norm','depth_orthogonal_norm']}
    passed=bool(max(max(r['reference_noise_norm'],r['moon_noise_norm']) for r in rows)<.1
                and max(derivative.values())<.02)
    report=dict(numerical_gate_passed=passed,scope='K2148 K=4 640K linear-opacity interpolation',
        refinements=rows,half_derivative_step_relative_change=derivative,
        tolerance='same pre-existing 0.1 noise-unit map and 2% derivative-step gates',
        absolute_completeness_passed=False,line_positions_validated=False,
        note='Passing numerical controls is not a hot-list or retrieval validation.')
    (root/'docs/ch4_opacity_numerical_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)
    if not passed:raise RuntimeError('hot-opacity numerical adapter gate failed')


if __name__=='__main__':main()
