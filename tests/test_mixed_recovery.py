from pathlib import Path
import sys
import tempfile

import numpy as np

scripts=Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0,str(scripts))
from mixed_recovery_core import MomentGeometry,OpacityEnvelope,PilotBank,project_null
from mixed_recovery_data import trial_design
from xds.orbit_search import bounded_improvement,empirical_tail
from xds.observing_contamination import time_whiten
sys.path.remove(str(scripts))


def test_mixed_recovery_moment_convolution_matches_explicit_sum():
    rng=np.random.default_rng(63241);modes=rng.normal(size=(7,3,5));profiles=rng.normal(size=(3,61))
    geom=MomentGeometry(dict(modes=modes,shifts=np.arange(-2,3)*.25,time=np.arange(48)))
    result=geom.evaluate(profiles,.25);expected=np.zeros_like(result)
    for m in range(7):
        for r in range(3):
            for k,shift in enumerate(range(-2,3)):
                for v in range(61):
                    if 0<=v-shift<61:expected[m,v]+=modes[m,r,k]*profiles[r,v-shift]
    assert np.allclose(result,expected,rtol=1e-12,atol=1e-12)


def test_mixed_recovery_interpolation_envelope_is_before_saturation():
    class Source:
        def __init__(self,a):self.a=a
        def evaluate(self,*args,**kwargs):return np.array(self.a)
    a=np.array([.1,1.,4.]);b=np.array([2.,3.,.2])
    envelope=OpacityEnvelope(Source(a),Source(b),.5)
    actual=-np.expm1(-envelope.evaluate(None))
    wrong=.5*(-np.expm1(-a)-np.expm1(-b))
    assert np.allclose(envelope.evaluate(None),.5*(a+b))
    assert np.max(abs(actual-wrong))>.1


def test_mixed_recovery_protocol_counts_and_independent_keys():
    rows=trial_design();assert len(rows)==288
    keys={(r['stream'],r['eta'],r['family'],r['draw']) for r in rows}
    assert len(keys)==288
    assert sum(r['stream']=='calibration' for r in rows)==156
    assert sum(r['stream']=='validation' for r in rows)==72
    assert sum(r['stream']=='injection' for r in rows)==60
    assert not any(r['eta']==.5 for r in rows if r['stream']=='calibration')
    assert sum(r['family']=='combined_random_mid' for r in rows)==12


def test_mixed_recovery_null_projection_is_orthogonal():
    rng=np.random.default_rng(63242);u=np.linalg.qr(rng.normal(size=(24,5)))[0]
    a=rng.normal(size=(4,6));b=project_null(a,u)
    assert np.max(abs(u.T@b.ravel()))<1e-12
    assert np.allclose(project_null(b,u),b)


def test_mixed_recovery_batch_search_metric_matches_full_projection():
    rng=np.random.default_rng(63243);nt=4;nv=5;rank=3
    rotation=np.linalg.qr(rng.normal(size=(nv,rank)))[0]
    u=np.linalg.qr(rng.normal(size=(nt*nv,2)))[0]
    coefficient=rng.normal(size=(2,rank))
    class Geometry:
        def orbit_weights(self,periods,phases,time,order):
            oi=[];ti=[];g=[];w=[]
            for i,(p,ph) in enumerate(zip(periods,phases)):
                for t in [0,2,3]:
                    oi.append(i);ti.append(t);g.append(0)
                    w.append([.1*np.sin(p+t),.2*np.cos(2*np.pi*ph+t)])
            return np.array(oi),np.array(ti),np.array(g),np.array(w)
    with tempfile.TemporaryDirectory() as directory:
        bank=PilotBank(Geometry(),np.arange(nt),coefficient,rotation,u,Path(directory))
        bank.periods=np.arange(1.,7.);bank.phases=np.arange(6)/6;bank.n_templates=6
        bank.build();data=np.stack([project_null(rng.normal(size=(nt,nv)),u) for _ in range(2)])
        bank.score_batch(data)
        for j in range(2):
            for i,(period,phase) in enumerate(zip(bank.periods,bank.phases)):
                z=project_null(time_whiten(bank.point_values(period,phase)@rotation.T,12),u)
                expected,_=bounded_improvement(np.sum(z*data[j]),np.sum(z*z))
                assert abs(expected-bank.batch_scores[j,i])<1e-6


def test_mixed_recovery_empirical_tail_resolution_and_ties():
    calibration=np.arange(39.)
    assert empirical_tail(calibration,100.)==.025
    assert empirical_tail(calibration,38.)==.05
    assert empirical_tail(calibration,37.)==.075
