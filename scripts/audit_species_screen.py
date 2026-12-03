"""Independent numerical controls for the strongest baseline local screen."""
import json
from pathlib import Path
import numpy as np
from screen_species_information import ScreenForward,SYSTEM
from species_screen_core import FourierGeometry
from xds.observing_contamination import time_whiten


def main():
    root=Path(__file__).resolve().parents[1]
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    raw=dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz'));geo=FourierGeometry(raw)
    state=[640.,1e-4,0.,1.]
    base=ScreenForward(root,'CH4','K2148',intervals,geo,0.)
    nominal=base.fields(state)
    reports=[]
    for label,step,npressure in [('fine_spectral',.125,3),('pressure',.25,5)]:
        refined=ScreenForward(root,'CH4','K2148',intervals,geo,0.,step,npressure)
        other=refined.fields(state);start=0;reference=[];moon=[]
        for bs,rs,c in zip(base.segments,refined.segments,base.counts):
            n=len(bs['nu']);keep=bs['keep']&rs['keep'];sigma=c['sigma'][keep]
            diff=(other-nominal)[:,:,start:start+n][:,:,keep]/sigma
            reference.append(np.sum(diff[:2],axis=0));moon.append(np.sum(diff[2:],axis=0));start+=n
        reports.append(dict(refinement=label,
            reference_noise_norm=float(np.linalg.norm(time_whiten(np.concatenate(reference,axis=1),12))),
            moon_noise_norm=float(np.linalg.norm(time_whiten(np.concatenate(moon,axis=1),12)))))
    usual=base.diagnose();half=base.diagnose(difference_scale=.5)
    difference={k:abs(usual[k]-half[k])/max(usual[k],1e-30) for k in ['kinematic_norm','depth_orthogonal_norm']}
    a=np.concatenate([raw['full'].reshape(96,-1),raw['missing'].reshape(96,-1)])
    recovered=geo.left@geo.modes.reshape(len(geo.modes),-1)
    shadow_error=float(np.linalg.norm(recovered[96:]-a[96:])/np.linalg.norm(a[96:]))
    passed=bool(max(max(r['reference_noise_norm'],r['moon_noise_norm']) for r in reports)<.1 and
        max(difference.values())<.02 and shadow_error<1e-5)
    report=dict(passed=passed,scope='CH4 K2148 baseline K=4 zero-offset, strongest baseline screen',
        geometry_rank=len(geo.modes),geometry_squared_tail=geo.tail,shadow_relative_compression_error=shadow_error,
        refinements=reports,halved_derivative_step_relative_change=difference,
        hot_line_completeness_passed=False,
        note='Numerical convergence does not certify a warm-atmosphere measured-line catalog or a calibrated recovery.')
    (root/'docs/species_screen_numerical_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)
    if not passed:raise RuntimeError('numerical screen gate failed; do not authorize recovery')


if __name__=='__main__':main()
