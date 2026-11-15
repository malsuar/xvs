"""New CO band spectra on the previous validated annular blocking geometry."""
import argparse
from dataclasses import asdict
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np
from build_favorable_libraries import AXES, optical_depth, spectra_from_tau
from compress_favorable_libraries import eigenspace
from xds.favorable_systems import SYSTEMS, stellar_moments_system
from xds.molecular import C, load_co_lines
from xds.multiband import BANDS


SYSTEM=SYSTEMS[-1]
RANK=128


def spectral_grid(band, step=.25):
    nu=band.grid();pivot=np.sqrt(band.lower*band.upper)
    x=C*np.log(nu/pivot);dv=C/1e5
    edges=np.r_[x-dv/2,x[-1]+dv/2]
    fine=np.arange(edges[0]-60,edges[-1]+60,step)
    return nu,pivot,edges,fine


def tau_band(root,system,geo,temp,band,step=.25):
    _,pivot,_,fine=spectral_grid(band,step)
    nu=pivot*np.exp(fine/C)
    lines=load_co_lines(root/'data/exomol/CO_Li2015',temp,float(nu[0]-5),float(nu[-1]+5))
    nodes,w=np.polynomial.legendre.leggauss(4)
    nr=int(geo['nr']);edges=np.linspace(1,(1+system.outer_thickness)**2,nr+1)
    radii=np.sqrt((edges[:-1,None]+edges[1:,None])/2+np.diff(edges)[:,None]/2*nodes)
    h0=system.scale_height*temp/system.temperature
    tau=[]
    for row in radii:
        values=[]
        for radius in row:
            pressure=.001*np.exp(-system.rp/h0*(1-1/radius))
            height=h0*radius**2
            column=1e-4*pressure*1e5/(1.380649e-23*temp)/1e6*np.sqrt(2*np.pi*radius*system.rp*1e5*height*1e5)
            values.append(optical_depth(nu,lines,temp,pressure,column))
        tau.append(values)
    return np.array(tau),w/2,dict(lines=len(lines.wavenumber),strength_fraction=lines.retained_strength_fraction)


def geometry(root):
    old=np.load(root/'outputs/favorable_lowg_neptune_radius.npz')
    return dict(np.load(str(old['geometry_file'])))


def physical_kernels(geo):
    rows=[geo['full'][g,t] for g in range(2) for t in [0,24,47]]
    for t in [-2.,0.,2.]:
        for branch,sign in enumerate([-1,1]):
            ids=np.linspace(0,len(geo['centers'])-1,17).astype(int)
            star=stellar_moments_system(np.full(len(ids),t),sign*geo['centers'][ids],SYSTEM)
            coeff=np.einsum('nmk,nm->nk',geo['left'][branch,ids],star)
            rows.extend(np.einsum('nm,mrv->nrv',coeff,geo['modes']))
    return np.array(rows)


def build(root,band):
    geo=geometry(root);nr=int(geo['nr']);nv=len(geo['shifts'])
    nu,pivot,edges,fine=spectral_grid(band)
    h=hashlib.sha256(Path(__file__).read_bytes())
    for file in ['src/xds/multiband.py','src/xds/molecular.py','scripts/build_favorable_libraries.py',
        'outputs/favorable_lowg_neptune_radius.npz']:
        h.update((root/file).read_bytes())
    h.update(band.name.encode());key=h.hexdigest()[:16]
    folder=root/'outputs/multiband_cache'/key;folder.mkdir(parents=True,exist_ok=True)
    tau_cache={}
    def tau_at(p):
        name=folder/f'tau_{p:.12g}.npz'
        if not name.exists():
            values,w,meta=tau_band(root,SYSTEM,geo,SYSTEM.temperature+80*p,band)
            np.savez_compressed(name,tau=values,weights=w)
            print(band.name,'opacity',p,meta,flush=True)
        return np.load(name)
    def profiles(p,shifts):
        saved=tau_at(p[0])
        return spectra_from_tau(saved['tau'],saved['weights'],p[1],fine,edges,shifts+1.5*p[2])
    scale=(SYSTEM.rp/695700)**2*((1+SYSTEM.outer_thickness)**2-1)
    basis_path=folder/'basis.npz'
    if basis_path.exists():basis=np.load(basis_path)['basis']
    else:
        rng=np.random.default_rng(63181)
        # State nodes are fixed without seeing noisy recovery or false alarms.
        points=list(itertools.product([-1.,1.],repeat=3))+[(0.,0.,0.)]
        points.extend(tuple(p) for p in rng.uniform(-.9,.9,(9,3)))
        kernels=physical_kernels(geo).reshape(-1,nr*nv);rows=[]
        for i,p in enumerate(points):
            local=profiles(p,geo['shifts']).reshape(nr*nv,-1)
            spectra=kernels@local;norm=np.linalg.norm(spectra,axis=1)
            rows.append(spectra[norm>1e-15]/norm[norm>1e-15,None])
            print(band.name,'basis snapshot',i+1,'/',len(points),flush=True)
        a=np.concatenate(rows)
        basis=np.linalg.qr(a.T@rng.normal(size=(len(a),RANK)),mode='reduced')[0]
        for _ in range(2):basis=np.linalg.qr(a.T@(a@basis),mode='reduced')[0]
        np.savez_compressed(basis_path,basis=basis)
    kernels=np.concatenate([geo['full'].reshape(-1,nr,nv),geo['modes']])
    lib=np.zeros((5,7,13,len(kernels),RANK))
    all_shifts=np.r_[geo['shifts'][0]+np.arange(-6,0)*.25,geo['shifts'],geo['shifts'][-1]+np.arange(1,7)*.25]
    for i,p_t in enumerate(AXES[0]):
        for j,p_x in enumerate(AXES[1]):
            path=folder/f'node_{i}_{j}.npz'
            if not path.exists():
                local=profiles((p_t,p_x,0.),all_shifts)@basis
                coeff=np.array([scale*kernels.reshape(len(kernels),-1)@local[:,k:k+nv].reshape(-1,RANK) for k in range(13)])
                np.savez_compressed(path,coefficients=coeff)
            lib[i,j]=np.load(path)['coefficients']
            print(band.name,'library node',i*7+j+1,'/35',flush=True)
    full=lib[:,:,:,:96].reshape(5,7,13,2,48,RANK)
    library=np.stack([full,np.zeros_like(full)],axis=-2);moving=-lib[:,:,:,96:]
    gram=np.einsum('abcms,abcns->mn',moving,moving,optimize=True)
    spatial,gtail=eigenspace(gram)
    reduced=np.einsum('mk,abcms->abcks',spatial,moving,optimize=True)
    gram=np.einsum('abcms,abcmr->sr',reduced,reduced,optimize=True)
    spectral,stail=eigenspace(gram)
    target=root/f'outputs/multiband_{band.name}.npz'
    np.savez_compressed(target,basis=basis,library=library,shadow_library=reduced@spectral,
        rotation=spectral,left=geo['left']@spatial,centers=geo['centers'],time=geo['time'],
        wavenumber=nu,system=json.dumps(asdict(SYSTEM)))
    report=dict(band=asdict(band),cache_key=key,spectral_rank=RANK,geometric_rank=spatial.shape[1],
        shadow_rank=spectral.shape[1],geometric_tail=gtail,spectral_tail=stail,
        library_sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    (root/f'docs/multiband_{band.name}_build.json').write_text(json.dumps(report,indent=2)+'\n')
    print('COMPLETE',band.name,report,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--band',choices=['H','M'],required=True)
    args=parser.parse_args();build(Path(__file__).resolve().parents[1],next(b for b in BANDS if b.name==args.band))
