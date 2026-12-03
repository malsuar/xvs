"""Shared deterministic assembly of disjoint spectral arms, not extra photons."""
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag
from build_favorable_libraries import AXES
from compress_favorable_libraries import eigenspace
from xds.favorable_systems import SYSTEMS, SystemShadow
from xds.local_spline_atmosphere import LocalSplineAtmosphere
from xds.multiband import BANDS, COVERAGES, observing_templates, arm_budget, combine_templates


SYSTEM=SYSTEMS[-1]


def load_band(root,name):
    path=root/('outputs/favorable_lowg_neptune_radius_fast.npz' if name=='K' else f'outputs/multiband_{name}.npz')
    return dict(np.load(path))


def assemble(root,coverage):
    bands=[next(b for b in BANDS if b.name==name) for name in COVERAGES[coverage]]
    saved=[load_band(root,b.name) for b in bands]
    ranks=[s['basis'].shape[1] for s in saved];nm=[s['shadow_library'].shape[-2] for s in saved]
    edges=np.r_[0,np.cumsum(ranks)];medges=np.r_[0,np.cumsum(nm)]
    # Each arm has an orthonormal spectral basis on different physical bins.
    basis=block_diag(*[s['basis'] for s in saved])
    library=np.concatenate([s['library'] for s in saved],axis=-1)
    moving=np.zeros((*saved[0]['shadow_library'].shape[:3],medges[-1],edges[-1]))
    for k,s in enumerate(saved):
        moving[:,:,:,medges[k]:medges[k+1],edges[k]:edges[k+1]]=s['shadow_library']@s['rotation'].T
    left=np.concatenate([s['left'] for s in saved],axis=-1)
    gram=np.einsum('abcms,abcns->mn',moving,moving,optimize=True)
    spatial,_=eigenspace(gram)
    moving=np.einsum('mk,abcms->abcks',spatial,moving,optimize=True);left=left@spatial
    gram=np.einsum('abcms,abcmr->sr',moving,moving,optimize=True)
    spectral,_=eigenspace(gram);moving=moving@spectral
    time=saved[0]['time']
    shadow=SystemShadow(AXES,moving,left,saved[0]['centers'],spectral,SYSTEM)
    model=LocalSplineAtmosphere(AXES,library,time,5)
    tpls=[observing_templates(root,b,s['wavenumber']) for b,s in zip(bands,saved)]
    budgets=[arm_budget(t) for t in tpls]
    sigma=np.concatenate([v[0]['sigma'] for v in budgets]);keep=np.concatenate([v[2] for v in budgets])
    return dict(bands=bands,saved=saved,basis=basis,library=library,shadow=shadow,model=model,
        templates=tpls,budgets=budgets,sigma=sigma,keep=keep,nuisance=combine_templates(tpls))
