"""Full-grid comparison of vectorized and original observation-space scores."""
import json
import time
from pathlib import Path
import numpy as np
from favorable_recovery import load_system,make_analysis,instrument_budget,generate_system,contaminants_for_system
from observing_contamination_pilot import templates
from xds.favorable_systems import SYSTEMS,SystemBank
from xds.observing_contamination import ReferenceOrbitBank,time_whiten
from xds.orbit_search import fit_null


def main():
    root=Path(__file__).resolve().parents[1];system=SYSTEMS[-1]
    saved,shadow,model=load_system(root,system);tpl=templates(root,saved)
    base=SystemBank(shadow,model.time);sigma,_=instrument_budget(tpl,3.)
    analysis=make_analysis(saved,shadow,model,base,tpl,sigma);rng=np.random.default_rng(63166)
    truth,_,_=generate_system(model,shadow,rng,system.phase_contact(),False)
    contaminants,_,_=contaminants_for_system(tpl,model.time,rng,'combined',system)
    keep=analysis['keep'];data=truth@analysis['transform']+(contaminants[:,keep]/sigma[keep])@analysis['q']
    data+=rng.normal(size=data.shape)+rng.normal(size=(1,data.shape[1]))/np.sqrt(12)
    start=time.perf_counter();null=fit_null(analysis['model'],time_whiten(data,12),1.);fit_time=time.perf_counter()-start
    condition=analysis['bank'].conditional(null,1.)
    start=time.perf_counter();a,fa=ReferenceOrbitBank.score_grid(analysis['bank'],condition);old_time=time.perf_counter()-start
    start=time.perf_counter();b,fb=analysis['bank'].score_grid(condition);fast_time=time.perf_counter()-start
    assert np.allclose(a,b,rtol=1e-10,atol=1e-10)
    assert np.allclose(fa,fb,rtol=1e-10,atol=1e-10)
    report=dict(passed=True,n_templates=base.n_templates,active_rows=len(base.oi),
        maximum_absolute_score_difference=float(np.max(abs(a-b))),
        maximum_absolute_blocking_difference=float(np.max(abs(fa-fb))),
        null_fit_seconds=fit_time,original_grid_seconds=old_time,vectorized_grid_seconds=fast_time,
        note='same simulated array, same nonlinear null, same full orbit bank; no threshold is chosen here')
    (root/'docs/favorable_score_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
