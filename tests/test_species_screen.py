import sys
from pathlib import Path
import tempfile
import numpy as np

scripts=Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0,str(scripts))
from species_screen_core import (FourierGeometry,hitran_table,rescale_strength,
    local_information,setting_budget,orthogonal_basis)
sys.path.remove(str(scripts))


def test_screen_fft_matches_explicit_shift_sum():
    rng=np.random.default_rng(63201);nt=3;nr=2;nv=5
    full=rng.uniform(size=(2,nt,nr,nv));missing=full*rng.uniform(size=full.shape)
    geo=dict(full=full,missing=missing,nr=nr,time=np.arange(nt),shifts=np.arange(-2,3)*.25)
    f=FourierGeometry(geo);profiles=rng.normal(size=(nr,51));modes=f.evaluate(profiles,.25)
    actual=f.left@modes;expected=np.zeros_like(actual)
    kernels=np.concatenate([full.reshape(2*nt,nr,nv),missing.reshape(2*nt,nr,nv)])
    for row in range(4*nt):
        for r in range(nr):
            for k,shift in enumerate(range(-2,3)):
                for j in range(51):
                    if 0<=j-shift<51:expected[row,j]+=kernels[row,r,k]*profiles[r,j-shift]
    assert np.allclose(actual,expected,rtol=1e-12,atol=1e-12)


def test_hitran_fixed_width_reader_and_296K_identity():
    row=f'{1:2d}{1:1d}{6400.125:12.6f}{1.2e-23:10.3E}{.001:10.3E}'+'.0600'+f'{.4:5.3f}{500.:10.4f}{.5:4.2f}{0.:8.6f}'
    row=row.ljust(160)+'\n'
    with tempfile.TemporaryDirectory() as directory:
        path=Path(directory)/'test.par';path.write_text(row)
        parsed=hitran_table([path])
    assert parsed.shape==(1,7)
    assert np.allclose(parsed[0],[1,1,6400.125,1.2e-23,.06,500,.5],rtol=1e-12)
    pf=np.array([[100,30],[296,174.],[1000,1200.]])
    assert np.allclose(rescale_strength(parsed[:,2],parsed[:,3],parsed[:,5],296.,pf),parsed[:,3],rtol=1e-14,atol=0)


def test_local_depth_control_removes_scalar_depth_not_orthogonal_shape():
    nt=8;nv=9;time=np.linspace(-1.9,1.9,nt)
    spectrum=np.arange(1.,nv+1);reference=np.tile(spectrum,(nt,1))
    signal=np.linspace(.1,.9,nt)[:,None]*spectrum
    derivatives=[np.zeros((2,nt,nv)) for _ in range(4)]
    result=local_information(signal,derivatives,reference,time)
    assert result['kinematic_norm']>1
    assert result['depth_orthogonal_norm']<1e-12
    spectrum2=np.sin(np.arange(nv));signal2=signal+spectrum2
    result2=local_information(signal2,derivatives,reference,time)
    assert result2['depth_orthogonal_norm']>0
    assert result2['depth_orthogonal_norm']<=result2['kinematic_norm']


def test_screen_rank_drops_duplicate_and_zero_nuisance_columns():
    a=np.arange(1.,15.);u,s=orthogonal_basis(np.c_[a,a*3,np.zeros_like(a)])
    assert u.shape==(14,1)
    assert np.linalg.norm(a-u@(u.T@a))<1e-12


def test_screen_budget_respects_reads_and_rejects_saturation():
    a=np.ones(20);segment=dict(wavelength=np.linspace(1.55,1.57,20),stellar_relative=a,
        transmission=a*.9,radiance=a*100,R=80000.,keep=a.astype(bool))
    counts,budget=setting_budget([segment],5.)
    assert budget['valid'] and budget['peak_e_pixel_read']<12900
    assert budget['pixels_per_bin']==10
    assert budget['live_seconds']+2*budget['reads']+30<=300
    bad=dict(segment,stellar_relative=a*1e6)
    counts,budget=setting_budget([bad],3.)
    assert counts is None and not budget['valid']


def test_screen_subset_is_selected_before_nuisance_projection():
    sys.path.insert(0,str(scripts))
    try:from screen_species_information import ScreenForward
    finally:sys.path.remove(str(scripts))
    model=object.__new__(ScreenForward)
    wave=np.linspace(1.5,1.6,20);sigma=np.linspace(.1,.2,20)
    nuisance=np.array([np.ones(20),np.arange(20.)])
    keep=np.ones(20,dtype=bool)
    model.segments=[dict(nu=np.arange(20),wavelength=wave,keep=keep,nuisance=nuisance)]
    model.counts=[dict(sigma=sigma)]
    u,_=orthogonal_basis(nuisance.T/sigma[:,None]);model.projectors=[u]
    rng=np.random.default_rng(63202);values=rng.normal(size=(4,8,20))
    result=model.protect(values,subset=(1.52,1.57))
    selected=(wave>=1.52)&(wave<=1.57)
    q,_=orthogonal_basis(nuisance[:,selected].T/sigma[selected,None])
    raw=values[:,:,selected]/sigma[selected]
    assert np.allclose(result,raw-(raw@q)@q.T)
    assert np.max(abs(result@q))<1e-12
