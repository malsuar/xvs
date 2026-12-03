"""Fetch padded PHOENIX and ESO SkyCalc spectra; archive exact provenance."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys
import numpy as np
from xds.multiband import BANDS


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--client-wheel')
    parser.add_argument('--download',action='store_true',help='bypass the versioned exact-input archive')
    args=parser.parse_args()
    if args.client_wheel:sys.path.insert(0,args.client_wheel)
    root=Path(__file__).resolve().parents[1];folder=root/'data/observing/multiband';folder.mkdir(exist_ok=True)
    expected_path=root/'docs/multiband_inputs.json'
    expected=json.loads(expected_path.read_text()) if expected_path.exists() else None
    archive=root/'data/observing/multiband_inputs.npz'
    if archive.exists() and not args.download:
        archive_meta=json.loads((root/'docs/multiband_archive.json').read_text())
        if expected is None or archive_meta['csv_sha256']!=expected['files']:
            raise RuntimeError('archive and frozen input manifest differ')
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=archive_meta['sha256']:
            raise RuntimeError('input archive checksum differs')
        with np.load(archive,allow_pickle=False) as saved:
            for name,digest in archive_meta['csv_sha256'].items():
                if Path(name).name!=name or not name.endswith('.csv'):
                    raise RuntimeError('invalid archived input filename')
                raw=saved[name].tobytes()
                if hashlib.sha256(raw).hexdigest()!=digest:raise RuntimeError('archived crop checksum differs')
                path=folder/name
                if path.exists() and path.read_bytes()!=raw:raise RuntimeError('existing input differs from archive')
                if not path.exists():path.write_bytes(raw)
        print('Exact archived input crops verified/restored',flush=True)
        return
    import requests
    from astropy.io import fits
    if not (folder/'phoenix.csv').exists():
        base='https://phoenix.astro.physik.uni-goettingen.de/data/v2.0/HiResFITS/'
        names=['WAVE_PHOENIX-ACES-AGSS-COND-2011.fits',
            'PHOENIX-ACES-AGSS-COND-2011/Z-0.0/lte05700-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits']
        arrays=[];sources=[]
        for name in names:
            r=requests.get(base+name,timeout=180);r.raise_for_status()
            arrays.append(fits.getdata(io.BytesIO(r.content)))
            sources.append(dict(url=base+name,sha256=hashlib.sha256(r.content).hexdigest()))
        wave=arrays[0]/1e4;keep=(wave>=1.55)&(wave<=4.95)
        np.savetxt(folder/'phoenix.csv',np.c_[wave[keep],arrays[1][keep]],delimiter=',',header='vacuum_wavelength_um,flux_erg_s_cm2_cm',comments='')
        (folder/'phoenix_provenance.json').write_text(json.dumps(dict(sources=sources),indent=2)+'\n')
        print('PHOENIX complete',int(keep.sum()),flush=True)
    from skycalc_cli.skycalc import SkyModel
    for band in BANDS:
        path=folder/f'sky_{band.name}.csv'
        if path.exists():continue
        # Reuse exactly the old K input; do not introduce a service-version change.
        if band.name=='K':
            path.write_bytes((root/'data/observing/skycalc_paranal.csv').read_bytes())
            (folder/'sky_K_provenance.json').write_bytes((root/'data/observing/skycalc_provenance.json').read_bytes())
            continue
        model=SkyModel();model.params.update(airmass=1.3,pwv=2.5,
            wmin=float(np.floor(1e7/band.upper)-3),wmax=float(np.ceil(1e7/band.lower)+3),
            wgrid_mode='fixed_spectral_resolution',wres=1000000,lsf_type='none',
            incl_moon='N',incl_therm='N',observatory='paranal')
        model.call();raw=model.getdata();table=fits.getdata(io.BytesIO(raw),1)
        (folder/f'sky_{band.name}.fits').write_bytes(raw)
        np.savetxt(path,np.c_[table['lam'],table['trans'],table['flux']],delimiter=',',
            header='vacuum_wavelength_nm,transmission,photons_s_m2_um_arcsec2',comments='')
        (folder/f'sky_{band.name}_provenance.json').write_text(json.dumps(dict(
            source='https://www.eso.org/observing/etc/doc/skycalc/helpskycalc.html',
            parameters=model.params,sha256=hashlib.sha256(raw).hexdigest()),indent=2)+'\n')
        print('Sky complete',band.name,len(table),flush=True)
    provenance={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.glob('*.csv'))}
    if expected is not None and provenance!=expected['files']:
        raise RuntimeError('upstream/cropped inputs changed: preserve the frozen manifest and use a new documented experiment')
    meta=dict(files=provenance,upstream={p.name:json.loads(p.read_text()) for p in folder.glob('*provenance.json')})
    (root/'docs/multiband_inputs.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':main()
