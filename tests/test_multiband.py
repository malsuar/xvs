import numpy as np
from xds.multiband import BANDS, COVERAGES, covered_interp, arm_budget, combine_templates
from xds.observing_contamination import time_whiten


def test_band_grids_are_disjoint_resolution_elements():
    for band in BANDS:
        nu=band.grid()
        assert nu[0]>band.lower and nu[-1]<band.upper
        assert np.allclose(np.diff(np.log(nu)),1e-5,rtol=1e-8,atol=1e-15)
    for coverage in COVERAGES.values():
        assert len(coverage)==len(set(coverage))
        intervals=sorted((b.lower,b.upper) for b in BANDS if b.name in coverage)
        assert all(a[1]<b[0] for a,b in zip(intervals,intervals[1:]))


def test_input_coverage_does_not_silently_extrapolate():
    assert np.allclose(covered_interp([1.5],[1,2],[3,4]),[3.5])
    try:covered_interp([.9],[1,2],[3,4])
    except ValueError:pass
    else:raise AssertionError('uncovered wavelengths were silently extrapolated')


def test_arm_linearity_includes_backgrounds_and_rejects_invalid_mode():
    a=np.ones(8);tpl=dict(wavelength=np.linspace(4.5,4.8,8),stellar_relative=a*.3,
        transmission=a*.9,radiance=a*1e7,disk=a)
    values,budget,keep=arm_budget(tpl)
    charge=sum(values[k] for k in ['source','sky','thermal','dark'])
    assert np.isclose(budget['peak_e_pixel_read'],2*np.max(charge)/(8*budget['reads_per_exposure']))
    assert budget['peak_e_pixel_read']<12900
    assert budget['live_seconds']+2*budget['reads_per_exposure']+30<=300
    assert keep.all()
    saturated=dict(tpl,radiance=a*1e15)
    try:arm_budget(saturated)
    except ValueError:pass
    else:raise AssertionError('background-saturated read was accepted')


def test_nuisance_spectra_do_not_cross_band_gaps():
    a=dict(x=np.arange(4.),nuisance=np.ones((6,4)))
    b=dict(x=np.arange(7.),nuisance=np.ones((6,7))*2)
    result=combine_templates([a,b])
    assert result.shape==(12,11)
    assert np.all(result[:6,4:]==0) and np.all(result[6:,:4]==0)
    assert np.all(result[:6,:4]==1) and np.all(result[6:,4:]==2)


def test_shared_reference_covariance_per_arm_and_joint_information():
    rng=np.random.default_rng(63183);nt=8;nref=12
    cov=np.eye(nt)+np.ones((nt,nt))/nref
    w=time_whiten(np.eye(nt),nref)
    assert np.allclose(w@cov@w.T,np.eye(nt))
    a=rng.normal(size=(nt,5));b=rng.normal(size=(nt,7))
    combined=time_whiten(np.c_[a,b],nref)
    assert np.isclose(np.sum(combined**2),np.sum(time_whiten(a,nref)**2)+np.sum(time_whiten(b,nref)**2))


def test_pretransformed_atmosphere_matches_observation_and_jacobian():
    from xds.local_spline_atmosphere import LocalSplineAtmosphere
    from xds.pretransformed_atmosphere import PretransformedAtmosphere
    from xds.observing_contamination import ObservedCOModel
    rng=np.random.default_rng(63184);axes=[np.linspace(-1,1,n) for n in [5,7,13]]
    time=np.linspace(-1.9,1.9,6)
    library=rng.normal(size=(5,7,13,2,len(time),2,8));library[:,:,:,:,:,1,:]=0
    transform=rng.normal(size=(8,11))
    old=ObservedCOModel(LocalSplineAtmosphere(axes,library,time,5),transform)
    new=PretransformedAtmosphere(axes,library,time,5,transform)
    for p in [np.zeros(30),rng.uniform(-.8,.8,30),np.ones(30),-np.ones(30)]:
        for a,b in zip(old.evaluate(p,0),new.evaluate(p,0)):
            assert np.allclose(a,b,rtol=1e-11,atol=1e-11)
