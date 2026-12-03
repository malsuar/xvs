"""Pinned partial extraction of public warm-water opacities for the mixture."""
import hashlib
import io
import json
from pathlib import Path
from urllib.parse import urlencode

import numpy as np

from fetch_ch4_opacity_reference import RangeFile,SHARE,serial,lower_bound


WATER_PATH=('/opacities/lines/line_by_line/H2O/1H2-16O/'
            '1H2-16O__POKAZATEL.R1e6_0.3-28mu.xsec.petitRADTRANS.h5')


def main():
    root=Path(__file__).resolve().parents[1]
    target=root/'data/screening/raw/h2o_pokazatel_k2148.npz'
    manifest=root/'docs/mixed_species_water_reference.json'
    expected=json.loads(manifest.read_text()) if manifest.exists() else None
    if target.exists():
        if expected is None or hashlib.sha256(target.read_bytes()).hexdigest()!=expected['crop_sha256']:
            raise RuntimeError('water reference differs from frozen snapshot')
        print('Verified frozen public warm-water crop',flush=True);return
    import h5py
    url=SHARE+'files/?'+urlencode(dict(p=WATER_PATH,dl=1))
    with RangeFile(url,block=262144) as raw:
        if expected is not None and (raw.etag,raw.total)!=(expected['source_etag'],expected['source_bytes']):
            raise RuntimeError('public water source changed; do not overwrite experiment')
        with h5py.File(raw,'r') as h:
            schema={}
            for key,value in h.items():
                item=dict(shape=value.shape,dtype=str(value.dtype),chunks=value.chunks,
                          attributes={k:serial(v) for k,v in value.attrs.items()})
                if value.size<=500:item['values']=serial(value[()])
                schema[key]=item
            if h['xsecarr'].attrs.get('units')!='cm^2/molecule':
                raise ValueError('unexpected water opacity units')
            t=h['t'][:];p=h['p'][:]
            selected=[500.,600.,700.,800.]
            ti=[int(np.flatnonzero(t==v)[0]) for v in selected];pi=np.flatnonzero(p<=.001)
            grid=h['bin_edges'];lo,hi=lower_bound(grid,3990.),lower_bound(grid,5160.)
            nu=grid[lo:hi];sigma=np.empty((len(pi),len(ti),len(nu)))
            for i,ip in enumerate(pi):
                for j,it in enumerate(ti):
                    sigma[i,j]=h['xsecarr'][int(ip),it,lo:hi]
                    print('WATER',p[ip],t[it],len(nu),raw.transferred,flush=True)
            if not np.all(np.isfinite(sigma)) or np.any(sigma<0) or not np.all(np.diff(nu)>0):
                raise ValueError('invalid water reference')
            buffer=io.BytesIO()
            np.savez_compressed(buffer,wavenumber=nu,pressure=p[pi],temperature=t[ti],cross_section=sigma)
            encoded=buffer.getvalue();digest=hashlib.sha256(encoded).hexdigest()
            if expected is not None and digest!=expected['crop_sha256']:
                raise RuntimeError('water extraction differs from frozen crop')
            target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(encoded)
            if expected is None:
                metadata=dict(source_url=url,documentation='https://petitradtrans.readthedocs.io/en/latest/content/available_opacities.html',
                    source='Public pRT high-resolution H2O POKAZATEL opacity product',
                    source_etag=raw.etag,source_bytes=raw.total,downloaded_bytes=raw.transferred,
                    source_schema=schema,range_checksums=raw.ranges,crop=str(target.relative_to(root)),crop_sha256=digest,
                    extraction=dict(wavenumber_request=[3990.,5160.],index_slice=[lo,hi],temperature=selected,pressure=p[pi].tolist()),
                    units='cm^2/molecule; primary isotopologue as supplied',
                    nominal_temperature_is_native=False,absolute_completeness_passed=False,line_positions_validated=False)
                manifest.write_text(json.dumps(metadata,indent=2)+'\n')
    print('Public water opacity crop extracted; no Monte Carlo',flush=True)


if __name__=='__main__':main()
