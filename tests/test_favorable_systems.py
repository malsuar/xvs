import numpy as np
from xds.favorable_systems import SYSTEMS,PilotSystem,stellar_moments_system,EARTH_RADIUS_KM,SystemBank
from xds.dynamics import moon_period_hours
from xds.moving_shadow import stellar_moments


def test_favorable_mass_period_and_physical_screens():
    for system in SYSTEMS:
        old=float(moon_period_hours(3,system.planet_mass_mj,system.planet_radius_rj))
        assert np.isclose(system.period(3)/old,np.sqrt(system.planet_mass_mj/system.total_mass))
        assert system.diagnostics()['instantaneous_screens_pass']
        axes=np.linspace(*system.separation_limits(),9)
        assert np.allclose(system.separation(system.period(axes)),axes)
        center=-3*np.cos(2*np.pi*system.phase_contact())
        assert np.isclose(center,1+5*system.scale_height/system.rp)
    assert SYSTEMS[-1].diagnostics()['mass_ratio']>.1
    assert SYSTEMS[-1].diagnostics()['reflex_velocity_semiamplitude_km_s']>1.


def test_general_stellar_moments_reproduce_legacy_geometry():
    system=PilotSystem('legacy_control',.7,1.1,.09*1.1*71492/EARTH_RADIUS_KM,3.,12.)
    for time in [-2.,-.3,1.8]:
        for center in [-1.,1.05]:
            assert np.allclose(stellar_moments_system(time,center,system),stellar_moments(time,center,system.rp),atol=1e-14)


def test_system_search_uses_own_period_bounds_and_keeps_grid_maximum():
    rng=np.random.default_rng(63163);system=SYSTEMS[-1];time=np.linspace(-1.5,1.5,4)
    states=rng.normal(size=(2,4,2,2));rotation=np.linalg.qr(rng.normal(size=(3,2)))[0]
    class Toy:
        library=np.zeros((1,2,2))
        def atmospheric_states(self,p):return states,None
        def orbit_weights(self,periods,phases,time,order):
            periods=np.atleast_1d(periods);phases=np.atleast_1d(phases)
            oi=np.repeat(np.arange(len(periods)),len(time));ti=np.tile(np.arange(len(time)),len(periods))
            theta=2*np.pi*(time[ti]/periods[oi]+phases[oi])
            return oi,ti,np.zeros(len(oi),dtype=int),np.c_[np.sin(theta),np.cos(theta)]
    toy=Toy();toy.system=system;toy.rotation=rotation
    bank=SystemBank(toy,time,4,8)
    null=dict(parameters=np.zeros((2,4,3)),u=np.linalg.qr(rng.normal(size=(12,2)))[0],residual=rng.normal(size=(4,3)))
    cond=bank.conditional(null,1.);scores,f=bank.score_grid(cond)
    for i,(period,phase) in enumerate(zip(bank.periods,bank.phases)):
        score,fraction=bank.score_point(cond,period,phase)
        assert np.isclose(score,scores[i]) and np.isclose(fraction,f[i])
        assert np.isclose(score,bank.score_point(cond,period,phase+1)[0])
    result,_=bank.search(null,1.)
    assert bank.limits[0]<=result['period']<=bank.limits[-1]
    assert result['statistic']>=scores.max()-1e-10
    from xds.fast_orbit_bank import FastSystemBank
    fast=FastSystemBank(toy,time,geometry=bank)
    fs,ff=fast.score_grid(cond)
    assert np.allclose(scores,fs,rtol=1e-13,atol=1e-13)
    assert np.allclose(f,ff,rtol=1e-13,atol=1e-13)


def test_bright_budget_checks_linearity_and_duty_cycle():
    import sys
    from pathlib import Path
    scripts=Path(__file__).resolve().parents[1]/'scripts';sys.path.insert(0,str(scripts))
    try:from favorable_recovery import instrument_budget
    finally:sys.path.remove(str(scripts))
    a=np.ones(4);tpl=dict(wavelength=np.linspace(2.28,2.35,4),stellar_relative=a,
        transmission=a*.95,radiance=a*100,disk=a)
    noises=[]
    for mag in [6.,3.]:
        sigma,budget=instrument_budget(tpl,mag)
        assert budget['peak_e_per_pixel_read']<12900
        assert budget['live_seconds']+2*budget['reads_per_exposure']+30<=300
        noises.append(np.median(sigma))
    assert 1/np.sqrt(10**1.2)<noises[1]/noises[0]<1
    try:instrument_budget(tpl,3.,area=978.)
    except ValueError:pass
    else:raise AssertionError('saturated bright-star scenario was accepted')


def test_compact_splines_equal_original_predictions_and_derivatives():
    from xds.nonlinear_atmosphere import CoherentCOModel
    from xds.local_spline_atmosphere import LocalSplineAtmosphere
    rng=np.random.default_rng(63164);axes=[np.linspace(-1,1,n) for n in [5,7,13]]
    time=np.linspace(-1.9,1.9,7)
    library=rng.normal(size=(5,7,13,2,len(time),2,5));library[:,:,:,:,:,1,:]=0
    old=CoherentCOModel(axes,library,time,5);new=LocalSplineAtmosphere(axes,library,time,5)
    for p in [rng.uniform(-1,1,(2,len(time),3)),np.ones((2,len(time),3)),-np.ones((2,len(time),3))]:
        a,da=old.fields_at(p);b,db=new.fields_at(p)
        assert np.allclose(a,b,rtol=1e-12,atol=1e-12)
        assert np.allclose(da,db,rtol=1e-12,atol=1e-12)
    coefficients=rng.uniform(-.9,.9,old.n_parameters)
    a,da,_=old.evaluate(coefficients,0);b,db,_=new.evaluate(coefficients,0)
    assert np.allclose(a,b,rtol=1e-12,atol=1e-12)
    assert np.allclose(da,db,rtol=1e-12,atol=1e-12)
