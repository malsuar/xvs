"""Public standard-catalog screen inputs; never silently substitute HITEMP."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys
import numpy as np
import requests
from astropy.io import fits


PARTITIONS={
    'H2O':'https://www.exomol.com/db/H2O/1H2-16O/POKAZATEL/1H2-16O__POKAZATEL.pf',
    'CH4':'https://www.exomol.com/db/CH4/12C-1H4/MM/12C-1H4__MM.pf'}
RANGES=[(4000.,5150.),(5500.,6900.)]


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--client-wheel');args=parser.parse_args()
    if args.client_wheel:sys.path.insert(0,args.client_wheel)
    root=Path(__file__).resolve().parents[1];folder=root/'data/screening/raw';folder.mkdir(parents=True,exist_ok=True)
    provenance={}
    def fetch(name,url,params=None):
        path=folder/name
        if not path.exists():
            response=requests.get(url,params=params,timeout=180);response.raise_for_status()
            if response.headers.get('Content-Type','').startswith('text/html'):raise ValueError('not a spectral data response')
            path.write_bytes(response.content)
        raw=path.read_bytes();provenance[name]=dict(url=url,parameters=params,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw))
        return raw
    for species,iso in [('H2O',1),('CH4',32)]:
        for lo,hi in RANGES:
            raw=fetch(f'{species}_{int(lo)}_{int(hi)}.par','https://hitran.org/lbl/api',
                dict(iso_ids_list=iso,numin=lo,numax=hi))
            if not raw.strip() or any(len(l)!=160 for l in raw.decode().splitlines()):raise ValueError('not HITRAN160 records')
            print(species,lo,hi,'lines',len(raw.splitlines()),flush=True)
        fetch(f'{species}.pf',PARTITIONS[species])
    # Only the missing short-H PHOENIX interval is added; old inputs are not edited.
    extra=folder/'phoenix_short_H.csv'
    if not extra.exists():
        base='https://phoenix.astro.physik.uni-goettingen.de/data/v2.0/HiResFITS/'
        names=['WAVE_PHOENIX-ACES-AGSS-COND-2011.fits',
            'PHOENIX-ACES-AGSS-COND-2011/Z-0.0/lte05700-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits']
        arrays=[];sources=[]
        for name in names:
            response=requests.get(base+name,timeout=180);response.raise_for_status()
            arrays.append(fits.getdata(io.BytesIO(response.content)))
            sources.append(dict(url=base+name,sha256=hashlib.sha256(response.content).hexdigest()))
        wave=arrays[0]/1e4;keep=(wave>=1.44)&(wave<1.55)
        np.savetxt(extra,np.c_[wave[keep],arrays[1][keep]],delimiter=',',header='vacuum_wavelength_um,flux_erg_s_cm2_cm',comments='')
        (folder/'phoenix_sources.json').write_text(json.dumps(sources,indent=2)+'\n')
    from skycalc_cli.skycalc import SkyModel
    for setting,lo,hi in [('H',1450.,1790.),('K',1960.,2470.)]:
        path=folder/f'sky_{setting}.csv';metadata=folder/f'sky_{setting}.json'
        if not path.exists():
            model=SkyModel();model.params.update(airmass=1.3,pwv=2.5,wmin=lo,wmax=hi,
                wgrid_mode='fixed_spectral_resolution',wres=1000000,lsf_type='none',
                incl_moon='N',incl_therm='N',observatory='paranal')
            model.call();raw=model.getdata();table=fits.getdata(io.BytesIO(raw),1)
            np.savetxt(path,np.c_[table['lam'],table['trans'],table['flux']],delimiter=',',
                header='vacuum_wavelength_nm,transmission,photons_s_m2_um_arcsec2',comments='')
            metadata.write_text(json.dumps(dict(parameters=model.params,raw_sha256=hashlib.sha256(raw).hexdigest()),indent=2)+'\n')
        provenance[path.name]=dict(source='https://www.eso.org/observing/etc/doc/skycalc/helpskycalc.html',
            request=json.loads(metadata.read_text()),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    provenance[extra.name]=dict(sources=json.loads((folder/'phoenix_sources.json').read_text()),
        sha256=hashlib.sha256(extra.read_bytes()).hexdigest())
    report=dict(catalog='HITRANonline public measured-line snapshot; edition not identified by raw response',
        hot_completeness_validated=False,HITEMP_access='registered account required; not downloaded or bypassed',files=provenance)
    target=root/'docs/species_screen_inputs.json'
    if target.exists() and json.loads(target.read_text())!=report:raise RuntimeError('input snapshot changed; do not overwrite previous experiment')
    target.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
