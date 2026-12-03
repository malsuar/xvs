"""Frozen small orbital recovery with new mixed/interpolation null calibration."""
import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from blind_co_recovery import write_csv
from mixed_recovery_core import PilotBank,OrbitGeometry,make_forward,project_null
from mixed_recovery_data import contamination_components,generate_trials
from species_screen_core import FourierGeometry
from xds.orbit_search import empirical_tail,binomial_interval


def fingerprint(root):
    h=hashlib.sha256()
    paths=list((root/'src/xds').glob('*.py'))
    paths += [root/'scripts'/name for name in ['mixed_recovery_core.py','mixed_recovery_data.py',
              'mixed_recovery_pilot.py','build_mixed_recovery.py','audit_mixed_recovery.py']]
    paths += [root/'outputs/mixed_recovery_library.npz',root/'docs/mixed_recovery_library.json',
              root/'docs/mixed_recovery_audit.json',root/'docs/mixed_recovery_protocol.md']
    for p in sorted(paths):h.update(str(p.relative_to(root)).encode());h.update(p.read_bytes())
    return h.hexdigest()


def summarize(root,folder):
    cfg=json.loads((folder/'config.json').read_text())
    if cfg['fingerprint']!=fingerprint(root):raise RuntimeError('pilot source changed; choose a new tag')
    rows=[json.loads(line) for line in (folder/'trials.jsonl').read_text().splitlines()]
    if len(rows)!=288 or {r['index'] for r in rows}!=set(range(288)):raise RuntimeError('incomplete/duplicated pilot')
    calibration={}
    for eta in [0.,1.]:
        for family in ['atmosphere','combined']:
            values=[r['statistic'] for r in rows if r['stream']=='calibration' and r['eta']==eta and r['family']==family]
            if len(values)!=39:raise RuntimeError('incorrect calibration group')
            calibration[f'{eta}_{family}']=np.array(values)
    decisions=[];rates=[]
    for r in rows:
        if r['stream']=='calibration':continue
        p={name:empirical_tail(values,r['statistic']) for name,values in calibration.items()}
        d=dict(r,p_robust=max(p.values()),flag_robust=max(p.values())<=.05)
        d['period_ratio']=r['period']/r['true_period'] if r['stream']=='injection' else None
        d['phase_error']=abs((r['phase']-r['true_phase']+.5)%1-.5) if r['stream']=='injection' else None
        d['orbit_match']=bool(r['stream']=='injection' and d['flag_robust'] and
                              abs(d['period_ratio']-1)<=.1 and d['phase_error']<=.05)
        decisions.append(d)
    groups=sorted({(d['stream'],d['eta'],d['family']) for d in decisions})
    for stream,eta,family in groups:
        group=[d for d in decisions if (d['stream'],d['eta'],d['family'])==(stream,eta,family)]
        if len(group)!=12:raise RuntimeError('incorrect validation/injection denominator')
        for name in ['flag_robust']+(['orbit_match'] if stream=='injection' else []):
            k=sum(d[name] for d in group);lo,hi=binomial_interval(k,len(group))
            rates.append(dict(stream=stream,eta=eta,family=family,rule=name,n=len(group),flags=k,
                fraction=k/len(group),ci95_low=lo,ci95_high=hi,
                no_overlap=sum((d['overlap_exposures'] or 0)==0 for d in group) if stream=='injection' else None))
    write_csv(root/'docs/mixed_recovery_pilot_calibration.csv',[r for r in rows if r['stream']=='calibration'])
    write_csv(root/'docs/mixed_recovery_pilot_decisions.csv',decisions)
    write_csv(root/'docs/mixed_recovery_pilot_rates.csv',rates)
    (root/'docs/mixed_recovery_pilot_config.json').write_text(json.dumps(cfg,indent=2)+'\n')
    print('VERIFIED 288 independent data draws; 576 interpolation-specific orbital searches',flush=True)


def run(root,tag):
    if not json.loads((root/'docs/mixed_recovery_audit.json').read_text())['passed']:
        raise RuntimeError('moving mixed-spectrum and score audit has not passed')
    library=dict(np.load(root/'outputs/mixed_recovery_library.npz'))
    build=json.loads((root/'docs/mixed_recovery_library.json').read_text())
    if hashlib.sha256((root/'outputs/mixed_recovery_library.npz').read_bytes()).hexdigest()!=build['sha256']:
        raise RuntimeError('physical library changed')
    folder=root/'outputs/mixed_recovery_runs'/tag;folder.mkdir(parents=True,exist_ok=True)
    config=dict(fingerprint=fingerprint(root),seed=63240,n_calibration_per_group=39,n_validation_per_group=12,
        n_injections_per_group=12,n_realizations=288,n_recipe_searches=576,alpha=.05,
        n_periods=73,n_phases=1024,interpolation_endpoints=[0.,1.],held_out_interpolation=.5,
        spectral_rank=build['joint_spectral_rank'],shadow_rank=build['shadow_spectral_rank'],
        null_rank=build['null_rank'],scope='local atmospheric fit; exact nonlinear patch spectra; conditional frame')
    cp=folder/'config.json'
    if cp.exists() and json.loads(cp.read_text())!=config:raise RuntimeError('source/config changed; choose a new tag')
    cp.write_text(json.dumps(config,indent=2)+'\n')
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    observer=make_forward(root,intervals,FourierGeometry(dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz'))),0.)
    physical,reduced=contamination_components(root,observer,library['q'])
    data,metadata,signals=generate_trials(library,physical,reduced)
    residuals=np.stack([project_null(d,library['null_basis']) for d in data])
    banks=[];geometry=OrbitGeometry(library)
    for i in [0,3]:
        bank=PilotBank(geometry,library['time'],library['shadows'][i]@library['shadow_rotation'],
                       library['shadow_rotation'],library['null_basis'],folder/f'bank_eta{i//3}')
        bank.build();bank.score_batch(residuals);banks.append(bank)
    path=folder/'trials.jsonl';old=[json.loads(l) for l in path.read_text().splitlines()] if path.exists() else []
    done={r['index'] for r in old};started=time.monotonic()
    examples=[]
    with path.open('a') as handle:
        for index,(r,residual) in enumerate(zip(metadata,residuals)):
            if index in done:continue
            fits=[bank.search(dict(residual=residual,index=index),1.)[0] for bank in banks]
            which=int(np.argmax([f['statistic'] for f in fits]));fit=fits[which]
            row=dict(r,statistic=fit['statistic'],period=fit['period'],phase=fit['phase'],amplitude=fit['blocking'],
                fitted_eta=float(which),grid_max=max(f['grid_max'] for f in fits),
                refinement_failures=sum(not c['refinement_success'] for f in fits for c in f['candidates']))
            if r['stream']=='injection':
                true=project_null(signals[index],library['null_basis'])
                row['known_orbit_projected_signal_norm']=float(np.linalg.norm(true))
            else:row['known_orbit_projected_signal_norm']=None
            handle.write(json.dumps(row)+'\n');handle.flush()
            if index%16==0 or index==len(metadata)-1:
                print('RECOVERY',index+1,'/288',r['stream'],r['family'],'elapsed',round(time.monotonic()-started),flush=True)
    summarize(root,folder)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--tag',default='pilot');parser.add_argument('--summarize-only',action='store_true')
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    if args.summarize_only:summarize(root,root/'outputs/mixed_recovery_runs'/args.tag)
    else:run(root,args.tag)
