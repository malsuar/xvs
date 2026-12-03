"""Referee figures and a reproducible summary of the small orbital pilot."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from mixed_recovery_pilot import fingerprint
from screen_species_information import SYSTEM


def read(root,name):
    with (root/'docs'/name).open() as stream:return list(csv.DictReader(stream))


def replay_map(root,folder,config,decisions):
    path=root/'outputs/mixed_recovery_score_map.npz'
    if path.exists():
        saved=dict(np.load(path))
        if str(saved['fingerprint'])!=config['fingerprint']:raise RuntimeError('score map belongs to different pilot')
        return saved
    from mixed_recovery_core import PilotBank,OrbitGeometry,make_forward,project_null
    from mixed_recovery_data import contamination_components,generate_trials
    from species_screen_core import FourierGeometry
    lib=dict(np.load(root/'outputs/mixed_recovery_library.npz'))
    intervals=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    observer=make_forward(root,intervals,FourierGeometry(dict(np.load(root/'outputs/multiband_cache/validation/geometry.npz'))),0.)
    physical,reduced=contamination_components(root,observer,lib['q'])
    data,metadata,_=generate_trials(lib,physical,reduced)
    selected=next(r for r in decisions if r['family']=='combined_fixed_mid' and int(r['draw'])==0)
    index=int(selected['index']);residual=project_null(data[index],lib['null_basis']);scores=[]
    for i in [0,3]:
        bank=PilotBank(OrbitGeometry(lib),lib['time'],lib['shadows'][i]@lib['shadow_rotation'],
                       lib['shadow_rotation'],lib['null_basis'],folder/f'bank_eta{i//3}')
        bank.build();bank.score_batch([residual]);scores.append(bank.batch_scores[0].reshape(73,1024))
    score=np.maximum(*scores)
    if abs(score.max()-float(selected['grid_max']))>1e-7:raise RuntimeError('deterministic map replay differs')
    saved=dict(score=score,period=bank.period_axis,phase=bank.phase_axis,index=np.array(index),
               true_period=np.array(float(selected['true_period'])),true_phase=np.array(float(selected['true_phase'])),
               fingerprint=np.array(config['fingerprint']))
    np.savez_compressed(path,**saved);return saved


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--tag',default='pilot');args=parser.parse_args()
    root=Path(__file__).resolve().parents[1];folder=root/'outputs/mixed_recovery_runs'/args.tag
    config=json.loads((folder/'config.json').read_text())
    if fingerprint(root)!=config['fingerprint']:raise RuntimeError('pilot sources/inputs changed')
    calibration=read(root,'mixed_recovery_pilot_calibration.csv')
    decisions=read(root,'mixed_recovery_pilot_decisions.csv');rates=read(root,'mixed_recovery_pilot_rates.csv')
    if len(calibration)!=156 or len(decisions)!=132:raise RuntimeError('pilot table counts differ')
    audit=json.loads((root/'docs/mixed_recovery_audit.json').read_text())
    colors=['#196f9b','#ce7d24','#578b4d','#aa4668']
    plt.rcParams.update({'font.size':11,'axes.titlesize':13,'axes.labelsize':12,'pdf.fonttype':42,'savefig.dpi':190})
    def save(fig,name):
        for suffix in ['png','pdf']:fig.savefig(root/f'outputs/{name}.{suffix}',bbox_inches='tight')
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(8.8,4.7),constrained_layout=True);boundaries=[]
    for k,(eta,family) in enumerate([(0.,'atmosphere'),(0.,'combined'),(1.,'atmosphere'),(1.,'combined')]):
        values=np.sort([float(r['statistic']) for r in calibration if float(r['eta'])==eta and r['family']==family])
        boundaries.append(values[-2]);ax.step(values,np.arange(1,40)/39,where='post',color=colors[k],label=f'eta={eta:.0f}: '+('weather' if family=='atmosphere' else 'weather + contaminants'))
    threshold=float(max(boundaries));ax.axvline(threshold,color='black',ls='--',lw=1.1,label='Robust 5% pilot boundary')
    ax.axhline(.95,color='.65',lw=.7);ax.set_xlabel('Maximum bounded-improvement score (free period, phase, recipe)')
    ax.set_ylabel('Empirical null CDF');ax.set_title('Fresh calibration: 39 independent nulls per family')
    ax.legend(fontsize=9,frameon=False);save(fig,'mixed_recovery_calibration')

    def rate_points(ax,group,offset,color,label):
        value=np.array([float(r['fraction']) for r in group]);lo=np.array([float(r['ci95_low']) for r in group]);hi=np.array([float(r['ci95_high']) for r in group])
        ax.errorbar(value,np.arange(len(group))+offset,xerr=np.stack([value-lo,hi-value]),fmt='o',color=color,capsize=3,label=label)
    fig,axes=plt.subplots(1,2,figsize=(12,5.1),constrained_layout=True)
    validation=[r for r in rates if r['stream']=='validation']
    flags=[r for r in rates if r['stream']=='injection' and r['rule']=='flag_robust']
    orbits=[r for r in rates if r['stream']=='injection' and r['rule']=='orbit_match']
    rate_points(axes[0],validation,0,colors[0],'Flagged nulls')
    axes[0].set_yticks(range(len(validation)),[f"eta={float(r['eta']):g}, "+('weather' if r['family']=='atmosphere' else 'combined') for r in validation])
    rate_points(axes[1],flags,-.1,colors[0],'Candidate flag')
    rate_points(axes[1],orbits,.1,colors[1],'Flag + orbit agreement')
    axes[1].set_yticks(range(len(flags)),[r['family'].replace('combined_','').replace('clean_','clean ').replace('_',' ') for r in flags])
    for ax in axes:
        ax.invert_yaxis();ax.set_xlim(-.025,1.025);ax.xaxis.set_major_formatter(PercentFormatter(1))
        ax.set_xlabel('Fraction; exact binomial 95% interval');ax.grid(axis='x',color='.9');ax.set_axisbelow(True)
    axes[0].set_title('Independent null validation (n=12 each)')
    axes[1].set_title('Moon injections (n=12 each)');axes[1].legend(fontsize=9,frameon=False,loc='lower right')
    save(fig,'mixed_recovery_rates')

    injections=[r for r in decisions if r['stream']=='injection']
    fig,ax=plt.subplots(figsize=(8.4,4.7),constrained_layout=True)
    for k,eta in enumerate([0.,.5,1.]):
        group=[r for r in injections if float(r['eta'])==eta]
        ax.scatter([float(r['period_ratio']) for r in group],[float(r['phase_error']) for r in group],s=30,color=colors[k],alpha=.75,label=f'True eta={eta:g}')
    marked=[r for r in injections if r['flag_robust']=='True']
    if marked:ax.scatter([float(r['period_ratio']) for r in marked],[float(r['phase_error']) for r in marked],s=95,facecolors='none',edgecolors='black',label='Candidate flag')
    ax.axhline(.05,color='.5',ls='--',lw=.8);ax.axvline(.9,color='.5',ls=':',lw=.8);ax.axvline(1.1,color='.5',ls=':',lw=.8)
    ax.set_xscale('log');ax.set_ylim(-.01,.51);ax.set_xlabel('Recovered / injected orbital period')
    ax.set_ylabel('Absolute phase error [cycles]');ax.set_title('A candidate flag is not necessarily the correct orbit')
    ax.legend(fontsize=9,frameon=False);save(fig,'mixed_recovery_orbits')

    replay=replay_map(root,folder,config,decisions)
    fig,ax=plt.subplots(figsize=(8.8,4.9),constrained_layout=True)
    im=ax.pcolormesh(replay['period'],replay['phase'],replay['score'].T,shading='nearest',cmap='viridis',rasterized=True)
    ax.scatter([replay['true_period']],[replay['true_phase']],marker='x',s=70,c='white',linewidths=1.8,label='Injected orbit')
    maximum=np.unravel_index(np.argmax(replay['score']),replay['score'].shape)
    ax.scatter([replay['period'][maximum[0]]],[replay['phase'][maximum[1]]],s=80,facecolors='none',edgecolors='white',label='Grid maximum')
    ax.set_xscale('log');ax.set_xlabel('Satellite period [h]');ax.set_ylabel('Orbital phase [cycles]')
    ax.set_title('Preselected midpoint injection: fixed phase, draw 0')
    ax.legend(fontsize=9,loc='upper left');fig.colorbar(im,ax=ax,label='Bounded-improvement score, not posterior probability')
    save(fig,'mixed_recovery_score_map')

    val=[r for r in decisions if r['stream']=='validation'];flagged=sum(r['flag_robust']=='True' for r in injections)
    matches=sum(r['orbit_match']=='True' for r in injections)
    limits=SYSTEM.period(SYSTEM.separation_limits())
    lines=['# Small mixed-atmosphere orbital recovery pilot','',
        '## Scope and main finding','',
        f'This experiment contains 288 independent data realizations and 576 interpolation-specific '
        f'orbital searches, with free period and phase. Among the 60 injected data sets, {flagged} '
        f'pass the robust candidate rule and {matches} additionally meet the predeclared orbit-agreement '
        f'diagnostic. Independent null validation produces {sum(r["flag_robust"]=="True" for r in val)}/72 flags. '
        'Small denominators and coarse empirical tails preclude a precise power/FAP estimate. '
        'Neither a candidate flag nor a maximum in the search map is by itself evidence that '
        'the injected moon orbit has been recovered.','',
        '## Preserved physical model','',
        'Retain the preceding synthetic 0.25 MJ,1.4 RJ planet, 4 RE opaque companion, '
        '666 K mixed CH4/H2O/CO atmosphere and K2148/K=4 count budget. Opacities are summed '
        'before saturation. The geometry, masses, companion radius, projected rotation and '
        'planetary reference frame are treated as known; this is not a target forecast or '
        'a full binary/companion-atmosphere model. No new favorable system was selected.','',
        'The observation retains 48 five-minute cadences (162 s live each), actual detector '
        'gaps/masks, R=80000, fixed source stellar/telluric weighting and 12 shared reference '
        'exposures. Photon noise is drawn once in a fixed orthonormal physical-information '
        'subspace; the shared-reference covariance is whitened exactly. The star/telluric '
        'residual experiment is a sensitivity surrogate, not validated ETC or pipeline performance. '
        'In particular it does not replace a full time-dependent observer-frame BERV/throughput calculation.','',
        '## Search and atmospheric treatment','',
        f'The period grid spans {limits[0]:.3f}--{limits[1]:.3f} h, set by the same instantaneous '
        'Roche/Hill and geometric screens, with 73 logarithmic periods and 1024 phases over '
        'the full cycle. Semimajor axis changes with period through Kepler\'s law, including '
        'the companion mass. Three separated peaks per interpolation endpoint are refined '
        'with the previous optimizer. Failed refinements retain their grid fallback and are '
        'not discarded. Instantaneous screens do not certify tidal survival.','',
        'The null is the local atmospheric tangent fit, not a global bounded nonlinear '
        'retrieval. It includes the 100-column molecular-abundance, temperature and tracer '
        'wind/width response from EACH endpoint recipe, plus a global reference-spectrum '
        'interpolation difference. Two depth shapes are free in every exposure. The joint '
        f'null rank is {config["null_rank"]}, after the depth projection; the joint spectral '
        f'rank is {config["spectral_rank"]}. The search uses the two nominal physical shadow '
        'spectra, optimizing amplitude in [0,1], period and phase after that shared null '
        'projection. It is an empirically calibrated conditional score, not a nonlinear '
        'likelihood-ratio theorem or simultaneous posterior on atmospheric/lunar parameters.','',
        'Nonlinear weather is present in the injected background AND lunar signal. Each '
        'limb is a coherent positive patch-area mixture of three exact radiative-transfer '
        'states: nominal 666 K, a 646 K cold anchor and a 686 K warm anchor. Their independent '
        'abundances, winds and widths are specified in the frozen protocol; time-varying '
        'softmax patch weights have five controls. This represents unresolved heterogeneity, '
        'not a single homogeneous atmosphere following an inferred temperature trajectory. '
        'Patch weights are constant within each five-minute exposure; the orbit itself '
        'is integrated at 16 quadrature points. The alternative templates are not updated '
        'to a joint nonlinear weather solution; that mismatch is explicitly tested by the pilot.','',
        'Interpolation endpoints eta=0/1 refer to linear opacity/T and log opacity/inverse-T '
        'recipes. The held-out eta=0.5 states average cross sections BEFORE saturation, not '
        'endpoint fluxes; their physical spectra do not train the fitted spectral/null basis. '
        'The statistic takes the maximum over both recovered endpoint recipes for EVERY '
        'calibration, validation and injection, so recipe selection is part of the look-elsewhere '
        'calibration. This envelope is not a probability distribution for the true molecular opacity.','',
        '## Fresh false-alarm calibration','',
        'There are four independent calibration groups of 39 draws: each interpolation '
        'endpoint with nonlinear weather alone or weather plus stellar/telluric residuals. '
        'The residual sensitivity ranges remain 3--15% retention of the stellar surrogate, '
        '0.1--0.5% telluric optical-depth error, and 3--15 m/s wavelength drift, correlated '
        'on 0.7 h. The same temporal realization spans all detector intervals; gaps are '
        'not bridged. No old CO-only or CH4-only threshold is reused.','',
        'Stored contamination peaks describe full coverage before masking; scores use only retained information coordinates.', '',
        r'$$p_f(T)=\frac{1+\#\{T_{{\rm cal},f}\ge T\}}{40},\qquad '
        r'p_{\rm robust}=\max_f p_f,\qquad p_{\rm robust}\le0.05.$$', '',
        f'The minimum attainable p is 0.025. For untied calibration scores, the robust '
        f'5% boundary is T>{threshold:.4f} (strictly greater than the largest second-highest '
        'score among the four groups). Decisions use the exact empirical count including '
        'ties, not this plot approximation. Fresh validation has 12 draws in each of six '
        'groups, including eta=0.5. Exact binomial 95% intervals are reported conditional '
        'on this fixed calibration. They are wide and do not establish a precisely controlled '
        '5% false-alarm rate for arbitrary real atmospheric variability.','',
        '| Validation truth | Candidate flags | Fraction | Exact 95% interval |',
        '|---|---:|---:|---:|']
    for r in rates:
        if r['stream']=='validation':
            lines.append(f'| eta={r["eta"]}, {r["family"]} | {r["flags"]}/{r["n"]} | '
                         f'{100*float(r["fraction"]):.1f}% | {100*float(r["ci95_low"]):.1f}--{100*float(r["ci95_high"]):.1f}% |')
    lines += ['', '## Injection recovery','',
        'The injected period is 47.664 h. Fixed-phase groups use the preceding contact phase; '
        'one group draws phase uniformly over the full orbit. All random-phase draws remain '
        'in the denominator, including zero-overlap configurations. Orbit agreement means '
        'a flagged candidate within 10% of the injected period and 0.05 phase cycles. It is '
        'a predeclared diagnostic, not a confidence interval or uniqueness criterion.','',
        '| Injection family | Candidate flags | Flag + orbit agreement | No-overlap draws |',
        '|---|---:|---:|---:|']
    for r in rates:
        if r['stream']=='injection' and r['rule']=='flag_robust':
            orbit=next(a for a in rates if a['stream']=='injection' and a['family']==r['family'] and a['rule']=='orbit_match')
            lines.append(f'| {r["family"]} | {r["flags"]}/{r["n"]} | {orbit["flags"]}/{orbit["n"]} | {r["no_overlap"]} |')
    lines += ['',
        'The complete rates CSV includes exact 95% intervals for every fraction. In particular, '
        'zero successes out of12 still permits a population success fraction up to about 26.5% '
        'at the two-sided exact 95% upper endpoint; this pilot is not a strong upper limit.','',
        '## Numerical checks and interpretation','',
        f'The nominal known-orbit residual norm under the expanded common null is '
        f'{audit["known_nominal_orbit_residual_norm"]:.3f}, compared with about 2.012 in the '
        'preceding single-recipe/free-abundance local diagnostic. The null flexibility, two '
        'depth shapes, interpolation envelope and moving-geometry approximation have changed; '
        'this difference is not a new photon gain or loss alone.','',
        'Direct checks at both nominal endpoint spectra and an off-grid midpoint orbit '
        'give 0.087--0.088 noise-unit map errors and about 1.93--1.94% relative shadow '
        'differences. They pass, but are close to the pre-existing 2% spatial/moment '
        'tolerance and should not be described as exact moving shadows. The batched score '
        f'agrees with explicit whitened/full-null-projected least squares within '
        f'{audit["explicit_score_max_error"]:.3g}. The held-out midpoint reference-compression '
        'error is at most 0.0032 noise units. Nonlinear patch spectra, finite stellar moments '
        'and interpolation approximations remain conditional modelling assumptions.','',
        'The preselected score-map example is contaminated midpoint injection draw0, not the '
        'best or most successful realization. Its replay reproduces the stored grid maximum. '
        'The colour map is a maximized score, not a posterior probability or confidence region.','',
        'These results should be used to assess whether a small mixed-opacity experiment '
        'recovers identifiable orbital structure under the adopted conditions, not to justify '
        'a larger favorable-population search merely because the local norm increased. '
        'A full joint nonlinear retrieval, target-specific instrumental treatment and '
        'independent spectroscopic line-position validation are outside this pilot.','',
        '## Implication for the referee response','',
        'We have now tested a small blind orbital search with a mixed CH4/H2O/CO '
        'atmosphere, nonlinear coherent patch variability, instrumental/contamination '
        'sensitivity assumptions, and an opacity-interpolation envelope. False alarms '
        'were recalibrated for the complete period, phase and interpolation search '
        'rather than inherited from the single-species diagnostics. The pilot does '
        'not demonstrate identifiable lunar orbits: no injected case passes both the '
        'candidate threshold and the predeclared orbital-agreement criterion. '
        'Consequently, favorable local signal norms must not be presented as blind '
        'orbital detections. The absence of flags in the small independent null '
        'validation is reassuring but is not a precise false-alarm certification.','',
        'Before expanding Monte Carlo, establish what additional independent '
        'information or explicitly justified external orbital constraints could '
        'break the observed period/phase ambiguity. More draws alone would refine '
        'the measured pilot rates, not increase the information in each observation. '
        'Any changed physical scenario, search bounds or detection rule requires a '
        'new protocol and new null calibration, not retuning this completed pilot.','',
        '## Figures','',
        '![Fresh null calibration](../outputs/mixed_recovery_calibration.png)','',
        '![Validation and recovery with finite-sample intervals](../outputs/mixed_recovery_rates.png)','',
        '![Orbital estimates versus injected truth](../outputs/mixed_recovery_orbits.png)','',
        '![Preselected phase-period search map](../outputs/mixed_recovery_score_map.png)','',
        '## Reproducibility','',
        'Configuration, calibration, validation/injection decisions and rates are versioned '
        'as `mixed_recovery_pilot_*.json/csv`. Seed63240 uses disjoint streams. Exact spectra '
        'and checkpointed trial JSONL remain in ignored output caches, pinned by the source '
        'and library manifests. The script refuses to resume if source/configuration changes. '
        'The preceding mixed, CH4, CO and multi-band experiments remain unchanged.','']
    (root/'docs/mixed_recovery_report.md').write_text('\n'.join(lines))
    files=list((root/'scripts').glob('*mixed_recovery*.py'))+[root/'docs/mixed_recovery_protocol.md',
        root/'docs/mixed_recovery_library.json',root/'docs/mixed_recovery_audit.json',
        root/'docs/mixed_recovery_pilot_config.json']
    files+=list((root/'docs').glob('mixed_recovery_pilot_*.csv'))
    files += [folder/'config.json',folder/'trials.jsonl',root/'outputs/mixed_recovery_library.npz']
    manifest=dict(realizations=288,recipe_specific_searches=576,robust_flags=flagged,orbit_matches=matches,
        independent_null_flags=sum(r['flag_robust']=='True' for r in val),independent_null_n=72,
        min_empirical_p=.025,files={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (root/'docs/mixed_recovery_run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Report and four PNG/PDF figures written; replay verified; no additional draws.',flush=True)


if __name__=='__main__':main()
