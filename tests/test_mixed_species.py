from dataclasses import replace
from pathlib import Path
import sys
import tempfile

import numpy as np

scripts=Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0,str(scripts))
from mixed_species_core import MixtureState,MixtureForward,sum_opacity,uncertainty_groups
from screen_species_information import ScreenForward
from species_screen_core import local_information
sys.path.remove(str(scripts))


def test_mixed_opacity_sums_before_saturation():
    a=np.array([[.2,.8,3.],[.5,2.,.1]])
    x=np.array([.4,.7]);tau=sum_opacity(a,x)
    actual=-np.expm1(-tau)
    individual=-np.expm1(-a*x[:,None])
    assert np.allclose(actual,individual[0]+individual[1]-individual[0]*individual[1])
    assert np.all(actual<=individual.sum(axis=0))
    assert np.max(individual.sum(axis=0)-actual)>.1


def test_mixed_opacity_pure_zero_and_species_permutation_limits():
    rng=np.random.default_rng(8502);a=rng.uniform(size=(3,4,12));x=np.array([.1,.2,.3])
    assert np.allclose(sum_opacity(a,[0,.2,0]),a[1]*.2)
    assert np.array_equal(sum_opacity(a,[0,0,0]),np.zeros((4,12)))
    assert np.allclose(sum_opacity(a,x),sum_opacity(a[[2,0,1]],x[[2,0,1]]))
    for bad in [[.1,-.1,.1],[.1,np.nan,.1]]:
        try:sum_opacity(a,bad)
        except ValueError:pass
        else:raise AssertionError('invalid abundance accepted')


def test_mixed_uncertainty_column_counts_and_nested_subspaces():
    rng=np.random.default_rng(8503);nt=8;nv=14
    names=['temperature','wind','micro','ln_CH4','ln_H2O','ln_CO',
           'wind_contrast_H2O','wind_contrast_CO','width_contrast_H2O','width_contrast_CO']
    derivatives={name:rng.normal(size=(2,nt,nv)) for name in names}
    groups=uncertainty_groups(derivatives)
    assert [len(v)*10 for v in groups.values()]==[40,60,100]
    signal=rng.normal(size=(nt,nv));reference=rng.normal(size=(nt,nv));time=np.linspace(-2,2,nt)
    norms=[local_information(signal,g,reference,time)['depth_orthogonal_norm'] for g in groups.values()]
    assert norms[0]>=norms[1]-1e-10 and norms[1]>=norms[2]-1e-10


def test_mixed_adapter_delegates_unit_abundance_with_weighted_opacity():
    previous=ScreenForward.fields
    received=[]
    def inspect(self,state):
        assert state==[666.,1.,0.,1.]
        nu,sigma=self.opacity_memory[(0,666.,1.)]
        assert np.allclose(sigma,2.3)
        received.append(self.cache)
        return np.ones((4,2,3))
    try:
        ScreenForward.fields=inspect
        with tempfile.TemporaryDirectory() as directory:
            m=object.__new__(MixtureForward);m.cache=Path(directory);m.pressure_nodes=3
            m.segments=[dict(pivot=4300.,fine=np.arange(3.))]
            values={'CH4':2.,'H2O':3.,'CO':5.}
            m.component=lambda i,species,t,micro:np.full((3,3),values[species])
            original=m.cache
            result=m.fields(MixtureState(abundances=(.1,.2,.3)))
            assert result.shape==(4,2,3) and m.cache==original
            assert received[0].parent==original
    finally:ScreenForward.fields=previous


def test_mixed_derivative_configuration_is_independent_per_species():
    m=object.__new__(MixtureForward);m.protect=lambda a:a
    # Use a polynomial map so that finite differences can be checked analytically.
    def fields(state):
        x=np.array(state.abundances)
        v=np.r_[state.temperature,state.wind,state.micro,x,state.wind_contrasts,state.width_contrasts]
        return np.broadcast_to(v,(4,2,10)).copy()
    m.fields=fields
    d=m.derivatives(MixtureState())
    assert len(d)==10
    assert np.allclose(d['ln_H2O'][...,4],5e-4*np.sinh(.05)/.05)
    assert np.count_nonzero(d['ln_H2O'])==4
    assert np.all(d['wind_contrast_CO'][...,7]==1.)
    pure=m.derivatives(MixtureState(abundances=(1e-4,0.,0.)))
    assert set(pure)=={'temperature','wind','micro','ln_CH4'}


def test_mixed_model_rejects_nonpositive_widths():
    m=object.__new__(MixtureForward)
    for state in [MixtureState(micro=0.),replace(MixtureState(),width_contrasts=(-1.1,0.))]:
        try:m.fields(state)
        except ValueError:pass
        else:raise AssertionError('non-positive width accepted')
