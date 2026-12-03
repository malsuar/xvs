"""Physical moving-shadow moments for the fixed small mixed recovery pilot."""
import hashlib
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy.linalg import svd

from mixed_recovery_core import ANCHORS,MomentGeometry,make_forward,row_basis,residual_basis
from species_screen_core import FourierGeometry
from xds.nonlinear_atmosphere import temporal_basis
from xds.observing_contamination import time_whiten


def main():
    root=Path(__file__).resolve().parents[1]
    audit=json.loads((root/'docs/mixed_species_numerical_audit.json').read_text())
    if not audit['numerical_gate_passed']:raise RuntimeError('mixed-species numerical gate failed')
    frozen=json.loads((root/'docs/mixed_species_run_manifest.json').read_text())
    for path,digest in frozen['files'].items():
        if hashlib.sha256((root/path).read_bytes()).hexdigest()!=digest:raise RuntimeError('frozen mixture changed')
    source=np.load(root/'outputs/favorable_lowg_neptune_radius.npz')
    geometric_path=Path(str(source['geometry_file']));moving=dict(np.load(geometric_path))
    direct=dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz'))
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    physical=FourierGeometry(direct);moments=MomentGeometry(moving)
    h=hashlib.sha256()
    paths=[Path(__file__),root/'scripts/mixed_recovery_core.py',geometric_path,root/'docs/mixed_species_run_manifest.json']
    for p in paths:h.update(p.read_bytes())
    key=h.hexdigest()[:16];folder=root/'outputs/mixed_recovery_cache'/key;folder.mkdir(parents=True,exist_ok=True)
    destination=root/'outputs/mixed_recovery_library.npz'
    meta=root/'docs/mixed_recovery_library.json'
    if destination.exists() and meta.exists():
        m=json.loads(meta.read_text())
        if m['build_key']==key and hashlib.sha256(destination.read_bytes()).hexdigest()==m['sha256']:
            print('VERIFIED existing mixed orbital library',flush=True);return
        raise RuntimeError('build source changed; archive the old library explicitly first')
    recipes=[];derivatives=[];observer=None
    for eta in [0.,1.,.5]:
        model=make_forward(root,intervals,physical,eta)
        moving_model=make_forward(root,intervals,moments,eta,True)
        for ai,state in enumerate(ANCHORS):
            checkpoint=folder/f'physical_{eta}_{ai}.npz'
            if checkpoint.exists():
                with np.load(checkpoint) as a:full=a['full'];shadow=a['shadow']
            else:
                print('PHYSICAL STATE',eta,ai,flush=True)
                full=model.protect(model.fields(state))[:2]
                shadow=-model.protect(moving_model.fields(state)).reshape(192,-1)[:len(moving['modes'])]
                np.savez_compressed(checkpoint,full=full,shadow=shadow)
            recipes.append(dict(eta=eta,anchor=ai,state=asdict(state),full=full,shadow=shadow))
        if eta in [0.,1.]:
            derivatives.append(model.derivatives(ANCHORS[0],extended=True))
        if observer is None:observer=model
    # Project two physical line-depth shapes per exposure before compression.
    depth=np.stack([recipes[i]['full'].sum(axis=0).mean(axis=0) for i in [0,3]])
    depth_basis=row_basis(depth).T
    def remove_depth(a):return a-(a@depth_basis)@depth_basis.T
    groups=[]
    for entry in recipes:
        if entry['eta']!=.5:
            groups.extend([row_basis(remove_depth(entry['shadow'])),
                           row_basis(remove_depth(entry['full']-recipes[0]['full']))])
    for d in derivatives:
        groups += [row_basis(remove_depth(a)) for a in d.values()]
    q=row_basis(np.concatenate(groups)).T
    references=np.stack([remove_depth(e['full'])@q for e in recipes])
    shadows=np.stack([remove_depth(e['shadow'])@q for e in recipes])
    b=temporal_basis(direct['time'],5);columns=[]
    for d in derivatives:
        for a in d.values():
            reduced=remove_depth(a)@q
            columns += [reduced[g]*b[:,k,None] for g in range(2) for k in range(5)]
    delta=(references[3]-references[0]).sum(axis=0)
    columns.append(delta) # One global interpolation recipe, not arbitrary eta(t).
    design=time_whiten(np.stack(columns,axis=-1),12).reshape(48*q.shape[1],-1)
    null_basis=residual_basis(design)
    # Only the lunar spectral subspace is required in the orbit score; the null
    # fit retains the larger joint physical/nuisance spectral subspace.
    _,s,v=svd(np.concatenate([shadows[0],shadows[3]]),full_matrices=False)
    shadow_rotation=v[s>s[0]*1e-12].T
    reconstruction=shadows[:6]-shadows[:6]@shadow_rotation@shadow_rotation.T
    checks=[]
    for i,entry in enumerate(recipes):
        full=remove_depth(entry['full']);shadow=remove_depth(entry['shadow'])
        checks.append(dict(eta=entry['eta'],anchor=entry['anchor'],
            full_error_noise_norm=float(np.linalg.norm(full-references[i]@q.T)),
            shadow_moment_relative_error=float(np.linalg.norm(shadow-shadows[i]@q.T)/np.linalg.norm(shadow))))
    if max(r['full_error_noise_norm'] for r in checks)>.1:raise RuntimeError('spectral compression gate failed')
    arrays=dict(q=q,depth_basis=depth_basis,references=references,shadows=shadows,
        shadow_rotation=shadow_rotation,null_basis=null_basis,time=direct['time'],
        centers=moving['centers'],left=moving['left'],modes=moving['modes'],shifts=moving['shifts'],
        recipes=np.array(json.dumps([{k:v for k,v in e.items() if k not in ['full','shadow']} for e in recipes])),
        build_key=np.array(key))
    np.savez_compressed(destination,**arrays)
    report=dict(build_key=key,sha256=hashlib.sha256(destination.read_bytes()).hexdigest(),
        geometry_file=str(geometric_path.relative_to(root)),geometry_sha256=hashlib.sha256(geometric_path.read_bytes()).hexdigest(),
        joint_spectral_rank=q.shape[1],shadow_spectral_rank=shadow_rotation.shape[1],null_rank=null_basis.shape[1],
        depth_spectral_rank=depth_basis.shape[1],orthogonality_error=float(np.linalg.norm(q.T@q-np.eye(q.shape[1]))),
        compression_checks=checks,source_geometry_relative_error=float(moving['geometry_error']),
        scope='local null; exact nonlinear patch-state spectra; midpoint held out of fitted basis',
        passed=True)
    meta.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
