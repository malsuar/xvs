import sys
from pathlib import Path

import numpy as np

scripts = Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0,str(scripts))
from ch4_opacity_core import temperature_mix,pressure_mix,ReferenceForward
from fetch_ch4_opacity_reference import RangeFile,lower_bound
from screen_species_information import ScreenForward
sys.path.remove(str(scripts))


class PublicSession:
    def __init__(self,body,changed=False,partial=True):
        self.body=body;self.calls=0;self.changed=changed;self.partial=partial

    def get(self,url,headers,timeout,stream):
        self.calls+=1
        start,end=map(int,headers['Range'].removeprefix('bytes=').split('-'))
        class Response:
            status_code=206 if self.partial else 200
            content=self.body[start:end+1]
            headers={'Content-Range':f'bytes {start}-{end}/{len(self.body)}',
                     'ETag':str(self.calls) if self.changed else 'content-hash',
                     'Last-Modified':str(self.calls)}
            url='https://example.org/public.h5'
            def raise_for_status(self):pass
            def close(self):pass
            def iter_content(self,chunk_size):yield self.content
        return Response()


def test_opacity_range_reader_seek_cache_and_stable_content():
    body=bytes(range(256))*2;s=PublicSession(body)
    with RangeFile('https://example.org/public.h5',s,block=32,limit=1024) as r:
        assert r.read(40)==body[:40]
        calls=s.calls
        r.seek(3);assert r.read(10)==body[3:13] and s.calls==calls
        r.seek(-12,2);assert r.read()==body[-12:]
        assert r.read()==b''
        assert r.transferred<len(body)


def test_opacity_range_reader_refuses_changed_or_full_response():
    for session in [PublicSession(bytes(range(80)),changed=True),
                    PublicSession(bytes(range(80)),partial=False)]:
        try:
            with RangeFile('https://example.org/public.h5',session,block=16) as r:r.read(3)
        except RuntimeError:pass
        else:raise AssertionError('unsafe public download accepted')


def test_opacity_range_reader_enforces_transfer_budget():
    try:
        with RangeFile('https://example.org/public.h5',PublicSession(b'x'*400),block=32,limit=40) as r:
            r.read(80)
    except RuntimeError:pass
    else:raise AssertionError('download budget was not enforced')


def test_opacity_temperature_nodes_and_no_extrapolation():
    t=np.array([493.,666.,900.]);a=np.arange(1.,19.).reshape(2,3,3)
    for mode in ['linear','log_inverse_T']:
        assert np.array_equal(temperature_mix(t,a,666.,mode),a[:,1])
        assert np.all(temperature_mix(t,a,640.,mode)>0)
        estimate=temperature_mix(t,a,666.,mode,omit=666.)
        assert estimate.shape==(2,3)
        try:temperature_mix(t,a,490.,mode)
        except ValueError:pass
        else:raise AssertionError('temperature extrapolation accepted')
    assert np.allclose(temperature_mix(t,a,(493+666)/2),.5*(a[:,0]+a[:,1]))


def test_opacity_pressure_interpolation_and_declared_low_pressure_limit():
    p=np.array([1e-6,1e-4,1e-3]);a=np.arange(1.,10.).reshape(3,3)
    assert np.array_equal(pressure_mix(p,a,0.),a[0])
    assert np.allclose(pressure_mix(p,a,(p[1]+p[2])/2),.5*(a[1]+a[2]))
    for bad in [-1e-5,.002]:
        try:pressure_mix(p,a,bad)
        except ValueError:pass
        else:raise AssertionError('invalid pressure accepted')


def test_opacity_subset_binary_search_matches_numpy():
    a=np.linspace(350.,33000.,1000)
    for x in [0,350,3990,5160,33000,40000]:
        assert lower_bound(a,x)==np.searchsorted(a,x)


def test_reference_adapter_preserves_production_integration_operator():
    import hashlib
    import tempfile
    old=ScreenForward.fields
    sentinel=np.arange(12.).reshape(3,4)
    class Reference:
        def evaluate(self,nu,temperature,pressure,micro):return nu*0+pressure+micro
    try:
        def receive(self,state):
            nu,opacity=self.opacity_memory[(0,640.,1.)]
            assert opacity.shape==(3,3)
            assert np.allclose(opacity[:,0],[1.,1.0005,1.001])
            return sentinel
        ScreenForward.fields=receive
        with tempfile.TemporaryDirectory() as directory:
            model=object.__new__(ReferenceForward)
            model.reference=Reference();model.pressure_nodes=3;model.cache=Path(directory)
            model.opacity_memory={};model.segments=[dict(pivot=4300.,fine=np.arange(3.))]
            assert model.fields([640.,1e-4,0.,1.]) is sentinel
    finally:ScreenForward.fields=old
