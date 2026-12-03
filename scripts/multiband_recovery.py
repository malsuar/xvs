"""Frozen blind phase/period experiment with paired multi-band contaminants."""
import argparse
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from scipy.linalg import qr
from multiband_common import assemble, SYSTEM
from build_favorable_libraries import AXES
from favorable_recovery import generate_system, contaminants_for_system
from blind_co_recovery import write_csv
from observing_contamination_pilot import FAMILIES
from xds.multiband import BANDS, COVERAGES
from xds.favorable_systems import SystemShadow, SystemBank
from xds.fast_orbit_bank import FastSystemBank
from xds.observing_contamination import spectral_metric, ObservedCOModel, time_whiten
from xds.pretransformed_atmosphere import PretransformedAtmosphere
from xds.orbit_search import fit_null, empirical_tail, binomial_interval


def fingerprint(root,config):
    h=hashlib.sha256(json.dumps(config,sort_keys=True).encode())
    # Freeze the complete numerical source, not just the top-level driver.
    paths=list((root/'src/xds').glob('*.py'))+[root/'scripts'/s for s in [
        'multiband_recovery.py','multiband_common.py','build_multiband_libraries.py',
        'validate_multiband.py','favorable_recovery.py','build_favorable_libraries.py',
        'observing_contamination_pilot.py','compress_favorable_libraries.py']]
    paths += [root/'outputs'/s for s in ['favorable_lowg_neptune_radius_fast.npz','multiband_M.npz','multiband_H.npz']]
    paths += [root/'docs/multiband_validation.json',root/'docs/multiband_inputs.json']
    paths += [root/'docs/multiband_algorithm_audit.json']
    paths += list((root/'data/observing/multiband').glob('*.csv'))
    for p in sorted(paths):h.update(str(p.relative_to(root)).encode());h.update(p.read_bytes())
    return h.hexdigest()


def setup(a):
    q,transform=spectral_metric(a['basis'],a['sigma'],a['keep'],a['nuisance'])
    shadow=a['shadow'];v,r=qr(transform.T@shadow.rotation,mode='economic')
    moving=SystemShadow(AXES,shadow.library@r.T,np.array([p(shadow.centers) for p in shadow.position]),shadow.centers,v,SYSTEM)
    model=PretransformedAtmosphere(AXES,a['library'],a['model'].time,5,transform)
    bank=FastSystemBank(moving,model.time,geometry=SystemBank(moving,model.time))
    return q,transform,model,bank


def run(root,args):
    validation=json.loads((root/'docs/multiband_validation.json').read_text())
    if not validation['passed']:raise RuntimeError('physical validation failed')
    if not json.loads((root/'docs/multiband_algorithm_audit.json').read_text())['passed']:
        raise RuntimeError('joint numerical algorithm audit failed')
    for r in validation['bands']:
        path=root/('outputs/favorable_lowg_neptune_radius_fast.npz' if r['band']=='K' else f"outputs/multiband_{r['band']}.npz")
        if hashlib.sha256(path.read_bytes()).hexdigest()!=r['library_sha256']:raise RuntimeError('validated library changed')
    a=assemble(root,args.coverage);q,transform,model,bank=setup(a)
    config=dict(system=asdict(SYSTEM),coverage=args.coverage,bands=COVERAGES[args.coverage],
        budgets=[dict(band=b.name,**budget[1]) for b,budget in zip(a['bands'],a['budgets'])],
        seed=63190,n_controls=5,n_periods=73,n_phases=1024,n_reference=12,alpha=.05,
        n_calibration=args.n_calibration,n_validation=args.n_validation,n_injections=args.n_injections,
        orbit_diagnostic_period_relative_tolerance=.10,orbit_diagnostic_phase_cycles=.05,
        scope='conditional simultaneous independent arms; same photons once per disjoint bin')
    config['fingerprint']=fingerprint(root,config)
    folder=root/'outputs/multiband_runs'/args.tag/args.coverage;folder.mkdir(parents=True,exist_ok=True)
    path=folder/'config.json'
    if path.exists() and json.loads(path.read_text())!=config:raise RuntimeError('source/config changed; choose new tag')
    path.write_text(json.dumps(config,indent=2)+'\n')
    raw=folder/'trials.jsonl';rows=[json.loads(l) for l in raw.read_text().splitlines()] if raw.exists() else []
    done={(r['stream'],r['family'],r['draw']) for r in rows}
    p=np.zeros((2,len(model.time),3))
    signal=a['shadow'].signal(p,float(SYSTEM.period(3)),SYSTEM.phase_contact(),model.time,order=16)
    observed=time_whiten(signal@transform,12);null=fit_null(model,np.zeros_like(observed),1.)
    residual=observed.ravel()-null['u']@(null['u'].T@observed.ravel())
    information=dict(coverage=args.coverage,full_norm=float(np.linalg.norm(observed)),
        kinematic_norm=float(np.linalg.norm(residual)),retained_bins=int(a['keep'].sum()),
        spectral_dimension=transform.shape[1],shadow_dimension=bank.shadow.library.shape[-1])
    (folder/'information.json').write_text(json.dumps(information,indent=2)+'\n')
    print(args.coverage,'INFORMATION',information,flush=True)
    started=time.monotonic()
    with raw.open('a') as handle:
        for stream,families,count,sid in [('calibration',FAMILIES,args.n_calibration,0),
            ('validation',FAMILIES,args.n_validation,1),
            ('injection',['clean_fixed','combined_fixed','combined_random'],args.n_injections,2)]:
            for fi,family in enumerate(families):
                for draw in range(count):
                    if (stream,family,draw) in done:continue
                    rng=np.random.default_rng(np.random.SeedSequence([63190,sid,fi,draw]))
                    phase=float(rng.uniform()) if family=='combined_random' else SYSTEM.phase_contact()
                    truth,_,snorm=generate_system(a['model'],a['shadow'],rng,phase,stream=='injection')
                    label=('atmosphere' if family=='clean_fixed' else 'combined') if stream=='injection' else family
                    noise=[];contaminants=[];peaks=[]
                    for band,tpl,budget in zip(a['bands'],a['templates'],a['budgets']):
                        # Reset to the SAME realization per band: correlated weather.
                        crng=np.random.default_rng(np.random.SeedSequence([63191,sid,fi,draw]))
                        contamination,stellar,telluric=contaminants_for_system(tpl,model.time,crng,label,SYSTEM)
                        bi=next(i for i,b in enumerate(BANDS) if b.name==band.name)
                        nrng=np.random.default_rng(np.random.SeedSequence([63192,sid,fi,draw,bi]))
                        n=len(tpl['x'])
                        white=nrng.normal(size=(len(model.time),n));reference=nrng.normal(size=n)/np.sqrt(12)
                        noise.append(white+reference);contaminants.append(contamination/budget[0]['sigma'])
                        peaks.append(dict(band=band.name,stellar=float(np.max(abs(stellar))*1e6),telluric=float(np.max(abs(telluric))*1e6)))
                    additive=np.concatenate(noise,axis=1)+np.concatenate(contaminants,axis=1)
                    data=truth@transform+additive[:,a['keep']]@q
                    null=fit_null(model,time_whiten(data,12),1.);search,_=bank.search(null,1.)
                    row=dict(coverage=args.coverage,stream=stream,family=family,draw=draw,
                        statistic=search['statistic'],period=search['period'],phase=search['phase'],blocking=search['blocking'],
                        true_period=float(SYSTEM.period(3)) if stream=='injection' else None,
                        true_phase=phase if stream=='injection' else None,
                        null_start_spread=null['start_spread'],signal_norm=snorm,
                        refinement_failures=sum(not c['refinement_success'] for c in search['candidates']))
                    handle.write(json.dumps(row)+'\n');handle.flush()
                    if draw%8==0 or draw==count-1:
                        print(args.coverage,stream,family,draw+1,'/',count,'seconds',round(time.monotonic()-started),flush=True)
    print('COMPLETE',args.coverage,flush=True)


def summarize(root,tag):
    rows=[];decisions=[];rates=[];information=[];configs={}
    for coverage in COVERAGES:
        folder=root/'outputs/multiband_runs'/tag/coverage
        cfg=json.loads((folder/'config.json').read_text());expected=cfg.copy();expected.pop('fingerprint')
        if fingerprint(root,expected)!=cfg['fingerprint']:raise RuntimeError('frozen source/input fingerprint differs')
        sample=[json.loads(l) for l in (folder/'trials.jsonl').read_text().splitlines()]
        for stream,families,n in [('calibration',FAMILIES,cfg['n_calibration']),
            ('validation',FAMILIES,cfg['n_validation']),('injection',['clean_fixed','combined_fixed','combined_random'],cfg['n_injections'])]:
            for f in families:
                group=[r for r in sample if r['stream']==stream and r['family']==f]
                if len(group)!=n or {r['draw'] for r in group}!=set(range(n)):raise RuntimeError('incomplete or duplicate group')
        configs[coverage]=cfg;information.append(json.loads((folder/'information.json').read_text()));rows+=sample
        cal={f:np.array([r['statistic'] for r in sample if r['stream']=='calibration' and r['family']==f]) for f in FAMILIES}
        these=[]
        for r in sample:
            if r['stream']=='calibration':continue
            ps={f:empirical_tail(v,r['statistic']) for f,v in cal.items()}
            r=dict(r,p_robust=max(ps.values()),p_atmosphere=ps['atmosphere'])
            r['flag_robust']=r['p_robust']<=.05;r['flag_atmosphere']=r['p_atmosphere']<=.05
            r['period_ratio']=r['period']/r['true_period'] if r['stream']=='injection' else None
            r['phase_error']=abs((r['phase']-r['true_phase']+.5)%1-.5) if r['stream']=='injection' else None
            r['orbit_diagnostic_match']=bool(r['stream']=='injection' and r['flag_robust'] and
                abs(r['period_ratio']-1)<=.1 and r['phase_error']<=.05)
            these.append(r)
        decisions+=these
        for stream,families in [('validation',FAMILIES),('injection',['clean_fixed','combined_fixed','combined_random'])]:
            for f in families:
                group=[r for r in these if r['stream']==stream and r['family']==f]
                for method,key in [('robust','flag_robust'),('atmosphere','flag_atmosphere'),('orbit','orbit_diagnostic_match')]:
                    if stream=='validation' and method=='orbit':continue
                    k=sum(r[key] for r in group);lo,hi=binomial_interval(k,len(group))
                    rates.append(dict(coverage=coverage,stream=stream,family=f,method=method,n=len(group),
                        flags=k,fraction=k/len(group),ci95_low=lo,ci95_high=hi))
    write_csv(root/f'docs/multiband_{tag}_calibration.csv',[r for r in rows if r['stream']=='calibration'])
    write_csv(root/f'docs/multiband_{tag}_decisions.csv',decisions)
    write_csv(root/f'docs/multiband_{tag}_rates.csv',rates);write_csv(root/f'docs/multiband_{tag}_information.csv',information)
    (root/f'docs/multiband_{tag}_configs.json').write_text(json.dumps(configs,indent=2)+'\n')
    print('VERIFIED',len(rows),'searches',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--tag',default='pilot')
    parser.add_argument('--coverage',choices=list(COVERAGES));parser.add_argument('--summarize-only',action='store_true')
    parser.add_argument('--n-calibration',type=int,default=64);parser.add_argument('--n-validation',type=int,default=32)
    parser.add_argument('--n-injections',type=int,default=24);args=parser.parse_args()
    root=Path(__file__).resolve().parents[1]
    if min(args.n_calibration,args.n_validation,args.n_injections)<1:parser.error('positive group sizes required')
    if args.summarize_only:summarize(root,args.tag)
    elif args.coverage:run(root,args)
    else:
        processes=[]
        try:
            for coverage in COVERAGES:
                cmd=[sys.executable,__file__,'--tag',args.tag,'--coverage',coverage,
                    '--n-calibration',str(args.n_calibration),'--n-validation',str(args.n_validation),'--n-injections',str(args.n_injections)]
                processes.append(subprocess.Popen(cmd,cwd=root))
            codes=[p.wait() for p in processes]
            if any(codes):raise RuntimeError('a coverage worker failed; completed checkpoints preserved')
        finally:
            for p in processes:
                if p.poll() is None:p.terminate();p.wait()
        summarize(root,args.tag)
