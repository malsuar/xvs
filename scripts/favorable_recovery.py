"""Conditional bright-host pilot: new atmospheres, counts and null calibration."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import time as clock
from dataclasses import asdict
from pathlib import Path
import numpy as np
from scipy.linalg import qr
from build_favorable_libraries import AXES
from observing_contamination_pilot import templates,contamination,FAMILIES
from blind_co_recovery import write_csv
from xds.favorable_systems import SYSTEMS,SystemShadow,SystemBank
from xds.fast_orbit_bank import FastSystemBank
from xds.nonlinear_atmosphere import CoherentCOModel,temporal_basis
from xds.local_spline_atmosphere import LocalSplineAtmosphere
from xds.observing_contamination import CountBudget,electron_budget,spectral_metric,ObservedCOModel,time_whiten
from xds.orbit_search import fit_null,empirical_tail,binomial_interval


def instrument_budget(tpl,magnitude,area=49.):
    """Choose a supported, linear DIT before outcomes; 2s/read +30s/nod overhead."""
    unit=electron_budget(tpl['wavelength'],tpl['stellar_relative'],tpl['transmission'],tpl['radiance'],
        CountBudget(area_m2=area,k_magnitude=magnitude,live_seconds=1.,reads_per_exposure=1,read_noise_e=12.))
    choices=[60,45,30,20,15,10,7,5,3,2,1.427]
    valid=[dit for dit in choices if 2*np.max(unit['source'])*dit/8<12900]
    if not valid:raise ValueError('no supported linear DIT: cannot grant a bright-star gain')
    dit=valid[0];reads=int((300-30)//(dit+2));live=reads*dit
    spec=CountBudget(area_m2=area,k_magnitude=magnitude,live_seconds=live,reads_per_exposure=reads,read_noise_e=12.)
    values=electron_budget(tpl['wavelength'],tpl['stellar_relative'],tpl['transmission'],tpl['radiance'],spec)
    keep=(tpl['transmission']>=.3)&(tpl['disk']>=.2)
    return values['sigma'],dict(**asdict(spec),dit_seconds=dit,
        peak_e_per_pixel_read=float(2*np.max(values['source'])/(8*reads)),
        sigma_median_ppm=float(np.median(values['sigma'][keep])*1e6),
        sigma_q16_ppm=float(np.quantile(values['sigma'][keep],.16)*1e6),
        sigma_q84_ppm=float(np.quantile(values['sigma'][keep],.84)*1e6))


def load_system(root,system):
    saved=np.load(root/f'outputs/favorable_{system.name}_fast.npz')
    if json.loads(str(saved['system']))!=asdict(system):raise RuntimeError('system changed: rebuild its physical library')
    shadow=SystemShadow(AXES,saved['shadow_library'],saved['left'],saved['centers'],saved['rotation'],system)
    model=LocalSplineAtmosphere(AXES,saved['library'],saved['time'],5)
    return saved,shadow,model


def make_analysis(saved,shadow,model,basebank,tpl,sigma):
    keep=(tpl['transmission']>=.3)&(tpl['disk']>=.2)
    q,transform=spectral_metric(saved['basis'],sigma,keep,tpl['nuisance'])
    v,r=qr(transform.T@shadow.rotation,mode='economic')
    moving=SystemShadow(AXES,shadow.library@r.T,np.array([p(shadow.centers) for p in shadow.position]),shadow.centers,v,shadow.system)
    observed=ObservedCOModel(model,transform)
    bank=FastSystemBank(moving,model.time,geometry=basebank)
    return dict(q=q,transform=transform,model=observed,bank=bank,keep=keep)


def generate_system(model,shadow,rng,phase,moon):
    controls=rng.uniform(-.3,.3,(2,3,3))
    p=np.einsum('gck,tk->gtc',controls,temporal_basis(model.time,3))
    amplitude=float(rng.uniform(.3,.9));sign=float(rng.choice([-1,1]));center=float(rng.uniform(-1.6,1.6));width=float(rng.uniform(.2,.6))
    p[:,:,2]+=sign*(amplitude/1.5)*np.exp(-.5*((model.time-center)/width)**2)[None,:]
    fields,_=model.fields_at(p,derivatives=False)
    reference=np.sum(fields[:,:,0],axis=0)-model.reference
    signal=shadow.signal(p,float(shadow.system.period(3.)),phase,model.time,order=16) if moon else np.zeros_like(reference)
    return reference+signal,p,float(np.linalg.norm(signal))


def contaminants_for_system(tpl,time,rng,family,system):
    _,stellar,telluric=contamination(tpl,time,rng,family)
    a=(30/365.25)**(2/3)*149597870.7
    mu=np.sqrt(1-(a*np.sin(2*np.pi*time/720)/695700)**2)
    intensity=(1-.4*(1-mu)-.25*(1-mu)**2)/(1-.4/3-.25/6)
    old_depth=(1.1*71492/695700)**2*intensity
    new_depth=(system.rp/695700)**2*intensity
    stellar*=((system.planet_radius_rj/1.1)**2*(1-old_depth)/(1-new_depth))[:,None]
    return stellar+telluric,stellar,telluric


def run_system(root,args,index):
    system=SYSTEMS[index]
    for audit in ['favorable_interpolation_audit.json','favorable_score_audit.json']:
        if not json.loads((root/'docs'/audit).read_text())['passed']:raise RuntimeError('acceleration audit failed')
    check=json.loads((root/f'docs/favorable_{system.name}_validation.json').read_text())
    if not check['passed']:raise RuntimeError('physical validation did not pass')
    compression=json.loads((root/f'docs/favorable_{system.name}_compression.json').read_text())
    if compression['raw_sha256']!=check['library_sha256']:raise RuntimeError('physical source differs from validated library')
    fast=root/f'outputs/favorable_{system.name}_fast.npz'
    if hashlib.sha256(fast.read_bytes()).hexdigest()!=compression['fast_sha256']:raise RuntimeError('accelerated library changed')
    saved,shadow,model=load_system(root,system);tpl=templates(root,saved)
    bank=SystemBank(shadow,model.time)
    schedules={};analyses={};sigmas={}
    for label,mag in [('8m_K6',6.),('8m_K3',3.)]:
        sigma,schedule=instrument_budget(tpl,mag);schedules[label]=schedule;sigmas[label]=sigma
        if label==args.budget_only:analyses[label]=make_analysis(saved,shadow,model,bank,tpl,sigma)
    config=dict(system=asdict(system),schedules=schedules,seed=63170,n_controls=5,
        n_calibration=args.n_calibration,n_validation=args.n_validation,n_injections=args.n_injections,
        n_periods=73,n_phases=1024,alpha=.05,n_reference=12,
        limitations='conditional planetary rest frame/centre track; not a full binary or target forecast')
    h=hashlib.sha256(json.dumps(config,sort_keys=True).encode())
    for name in ['scripts/favorable_recovery.py','src/xds/favorable_systems.py','scripts/build_favorable_libraries.py',
        'src/xds/nonlinear_atmosphere.py','src/xds/observing_contamination.py','src/xds/orbit_search.py',
        'src/xds/local_spline_atmosphere.py',
        'src/xds/fast_orbit_bank.py',
        'scripts/observing_contamination_pilot.py',f'outputs/favorable_{system.name}_fast.npz',
        'scripts/compress_favorable_libraries.py',
        f'docs/favorable_{system.name}_validation.json',
        'data/observing/skycalc_paranal.csv','data/observing/phoenix_5700_4p5.csv']:
        h.update((root/name).read_bytes())
    config['fingerprint']=h.hexdigest()
    folder=root/'outputs/favorable_runs'/args.tag/system.name;folder.mkdir(parents=True,exist_ok=True)
    metadata=folder/f'config_{args.budget_only}.json'
    if metadata.exists() and json.loads(metadata.read_text())!=config:raise RuntimeError('source/config changed; choose new tag')
    metadata.write_text(json.dumps(config,indent=2)+'\n')
    raw=folder/f'trials_{args.budget_only}.jsonl'
    rows=[json.loads(line) for line in raw.read_text().splitlines()] if raw.exists() else []
    done={(r['budget'],r['stream'],r['family'],r['draw']) for r in rows}
    info=[]
    p=np.zeros((2,len(model.time),3));moon=shadow.signal(p,float(system.period(3)),system.phase_contact(),model.time,order=16)
    for label,analysis in analyses.items():
        data=time_whiten(moon@analysis['transform'],12)
        null=fit_null(analysis['model'],np.zeros_like(data),1.)
        u=null['u'];q=data.ravel()-u@(u.T@data.ravel())
        info.append(dict(system=system.name,budget=label,**schedules[label],full_signal_norm=float(np.linalg.norm(data)),
            known_orbit_kinematic_norm=float(np.linalg.norm(q)),peak_physical_ppm=float(np.max(abs(moon@saved['basis'].T))*1e6)))
    write_csv(root/f'docs/favorable_{system.name}_{args.budget_only}_information.csv',info)
    started=clock.monotonic()
    with raw.open('a') as handle:
        for stream,labels,count,sid in [('calibration',FAMILIES,args.n_calibration,0),('validation',FAMILIES,args.n_validation,1),
            ('injection',['clean_fixed','combined_fixed','combined_random'],args.n_injections,2)]:
            for fi,label in enumerate(labels):
                for draw in range(count):
                    if all((b,stream,label,draw) in done for b in analyses):continue
                    rng=np.random.default_rng(np.random.SeedSequence([63170,index,sid,fi,draw]))
                    phase=float(rng.uniform()) if label=='combined_random' else system.phase_contact()
                    truth,p,signal_norm=generate_system(model,shadow,rng,phase,stream=='injection')
                    family=('atmosphere' if label=='clean_fixed' else 'combined') if stream=='injection' else label
                    contaminants,stellar,telluric=contaminants_for_system(tpl,model.time,rng,family,system)
                    keep=(tpl['transmission']>=.3)&(tpl['disk']>=.2)
                    white=rng.normal(size=(len(model.time),int(keep.sum())))
                    reference=rng.normal(size=int(keep.sum()))/np.sqrt(12)
                    for budget,analysis in analyses.items():
                        key=(budget,stream,label,draw)
                        if key in done:continue
                        sigma=sigmas[budget]
                        data=truth@analysis['transform']+(contaminants[:,keep]/sigma[keep])@analysis['q']
                        data+=(white+reference)@analysis['q']
                        null=fit_null(analysis['model'],time_whiten(data,12),1.)
                        search,_=analysis['bank'].search(null,1.)
                        row=dict(system=system.name,budget=budget,stream=stream,family=label,draw=draw,
                            statistic=search['statistic'],period=search['period'],phase=search['phase'],blocking=search['blocking'],
                            true_period=float(system.period(3)) if stream=='injection' else None,
                            true_phase=phase if stream=='injection' else None,signal_norm=signal_norm,
                            null_start_spread=null['start_spread'],
                            refinement_failures=sum(not c['refinement_success'] for c in search['candidates']),
                            stellar_peak_ppm=float(np.max(abs(stellar[:,keep]))*1e6),telluric_peak_ppm=float(np.max(abs(telluric[:,keep]))*1e6))
                        handle.write(json.dumps(row)+'\n');handle.flush();rows.append(row);done.add(key)
                    if draw%8==0 or draw==count-1:print(system.name,stream,label,draw+1,'/',count,'elapsed',round(clock.monotonic()-started,1),'s',flush=True)
    print('COMPLETE',system.name,len(rows),flush=True)


def summarize(root,tag):
    rows=[];decisions=[];rates=[]
    for system in SYSTEMS:
        folder=root/'outputs/favorable_runs'/tag/system.name
        sample=[];configs=[];information=[]
        for budget in ['8m_K6','8m_K3']:
            sample.extend(json.loads(line) for line in (folder/f'trials_{budget}.jsonl').read_text().splitlines())
            configs.append(json.loads((folder/f'config_{budget}.json').read_text()))
            with (root/f'docs/favorable_{system.name}_{budget}_information.csv').open() as handle:information+=list(csv.DictReader(handle))
        if configs[0]!=configs[1]:raise RuntimeError('brightness workers used different procedures')
        config=configs[0]
        (root/f'docs/favorable_{system.name}_{tag}_config.json').write_text(json.dumps(config,indent=2)+'\n')
        write_csv(root/f'docs/favorable_{system.name}_information.csv',information)
        expected=2*(4*(config['n_calibration']+config['n_validation'])+3*config['n_injections'])
        if len(sample)!=expected or len({(r['budget'],r['stream'],r['family'],r['draw']) for r in sample})!=expected:
            raise RuntimeError('incomplete/duplicated system sample')
        rows+=sample
        for budget in ['8m_K6','8m_K3']:
            cal={f:np.array([r['statistic'] for r in sample if r['budget']==budget and r['stream']=='calibration' and r['family']==f]) for f in FAMILIES}
            for row in sample:
                if row['budget']!=budget or row['stream']=='calibration':continue
                ps={f:empirical_tail(v,row['statistic']) for f,v in cal.items()}
                other=dict(row,p_atmosphere=ps['atmosphere'],p_robust=max(ps.values()))
                other.update(flag_atmosphere=other['p_atmosphere']<=.05,flag_robust=other['p_robust']<=.05)
                other['period_ratio']=row['period']/row['true_period'] if row['stream']=='injection' else None
                other['phase_error']=abs((row['phase']-row['true_phase']+.5)%1-.5) if row['stream']=='injection' else None
                decisions.append(other)
            for stream,labels in [('validation',FAMILIES),('injection',['clean_fixed','combined_fixed','combined_random'])]:
                for label in labels:
                    group=[r for r in decisions if r['system']==system.name and r['budget']==budget and r['stream']==stream and r['family']==label]
                    for method in ['atmosphere','robust']:
                        k=sum(r['flag_'+method] for r in group);lo,hi=binomial_interval(k,len(group))
                        rates.append(dict(system=system.name,budget=budget,stream=stream,family=label,calibration=method,
                            n=len(group),flags=k,fraction=k/len(group),ci95_low=lo,ci95_high=hi))
    write_csv(root/f'docs/favorable_{tag}_calibration.csv',[r for r in rows if r['stream']=='calibration'])
    write_csv(root/f'docs/favorable_{tag}_decisions.csv',decisions);write_csv(root/f'docs/favorable_{tag}_rates.csv',rates)
    write_csv(root/f'docs/favorable_{tag}_systems.csv',[s.diagnostics() for s in SYSTEMS])
    print('VERIFIED',len(rows),'searches',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--tag',default='pilot')
    parser.add_argument('--system-index',type=int,default=-1)
    parser.add_argument('--budget-only',choices=['8m_K6','8m_K3'])
    parser.add_argument('--n-calibration',type=int,default=64);parser.add_argument('--n-validation',type=int,default=32)
    parser.add_argument('--n-injections',type=int,default=24);parser.add_argument('--summarize-only',action='store_true')
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    if args.summarize_only:summarize(root,args.tag)
    elif args.system_index>=0:
        if args.budget_only is None:raise ValueError('a worker must specify --budget-only')
        run_system(root,args,args.system_index)
    else:
        folder=root/'outputs/favorable_runs'/args.tag;folder.mkdir(parents=True,exist_ok=True)
        processes=[];handles=[]
        try:
            for index in range(len(SYSTEMS)):
                for budget in ['8m_K6','8m_K3']:
                    log=(folder/f'worker{index}_{budget}.log').open('a');handles.append(log)
                    processes.append(subprocess.Popen([sys.executable,__file__,*sys.argv[1:],'--system-index',str(index),
                        '--budget-only',budget],stdout=log,stderr=subprocess.STDOUT))
            while any(p.poll() is None for p in processes):
                if any(p.poll() not in [None,0] for p in processes):raise RuntimeError('worker failed; inspect logs')
                clock.sleep(15)
                count=sum(len(p.read_text().splitlines()) for p in folder.glob('*/trials_*.jsonl'))
                print('Checkpointed searches:',count,flush=True)
            if any(p.returncode for p in processes):raise RuntimeError('worker failed; inspect logs')
        finally:
            for p in processes:
                if p.poll() is None:p.terminate()
            for p in processes:p.wait()
            for h in handles:h.close()
        summarize(root,args.tag)
