"""Check exact local-support spline evaluation against cardinal interpolation."""
import json
import time
from pathlib import Path
import numpy as np
from xds.favorable_systems import SYSTEMS
from xds.nonlinear_atmosphere import CoherentCOModel
from xds.local_spline_atmosphere import LocalSplineAtmosphere
from build_favorable_libraries import AXES


def main():
    root=Path(__file__).resolve().parents[1];rows=[]
    for i,system in enumerate(SYSTEMS):
        saved=np.load(root/f'outputs/favorable_{system.name}_fast.npz')
        old=CoherentCOModel(AXES,saved['library'],saved['time'],5)
        new=LocalSplineAtmosphere(AXES,saved['library'],saved['time'],5)
        rng=np.random.default_rng([63165,i]);p=rng.uniform(-.9,.9,(2,len(saved['time']),3))
        start=time.perf_counter();a,da=old.fields_at(p);old_time=time.perf_counter()-start
        start=time.perf_counter();b,db=new.fields_at(p);new_time=time.perf_counter()-start
        coeff=rng.uniform(-.8,.8,30);x,jx,_=old.evaluate(coeff,0.);y,jy,_=new.evaluate(coeff,0.)
        row=dict(system=system.name,field_max_absolute_error=float(np.max(abs(a-b))),
            derivative_max_absolute_error=float(np.max(abs(da-db))),
            prediction_max_absolute_error=float(np.max(abs(x-y))),jacobian_max_absolute_error=float(np.max(abs(jx-jy))),
            cardinal_seconds=old_time,local_seconds=new_time)
        assert max(row[k] for k in ['field_max_absolute_error','derivative_max_absolute_error',
            'prediction_max_absolute_error','jacobian_max_absolute_error'])<1e-12
        rows.append(row);print(row,flush=True)
    (root/'docs/favorable_interpolation_audit.json').write_text(json.dumps(dict(passed=True,
        method='same tensor-product cubic spline; exact coefficient transform and compact 4x4x4 support',checks=rows),indent=2)+'\n')


if __name__=='__main__':main()
