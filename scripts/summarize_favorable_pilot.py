"""Verify the frozen pilot and write the quantitative referee working report."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import scipy
from xds.favorable_systems import SYSTEMS
from xds.orbit_search import binomial_interval


def read(path):
    with path.open() as f:return list(csv.DictReader(f))


def main(tag):
    root=Path(__file__).resolve().parents[1]
    calibration=read(root/f'docs/favorable_{tag}_calibration.csv');decisions=read(root/f'docs/favorable_{tag}_decisions.csv')
    rates=read(root/f'docs/favorable_{tag}_rates.csv');rows=calibration+decisions
    assert len({tuple(r[k] for k in ['system','budget','stream','family','draw']) for r in rows})==len(rows)
    information=[];configs=[]
    for system in SYSTEMS:
        config=json.loads((root/f'docs/favorable_{system.name}_{tag}_config.json').read_text());configs.append(config)
        expected=config.copy();expected.pop('fingerprint')
        h=hashlib.sha256(json.dumps(expected,sort_keys=True).encode())
        for name in ['scripts/favorable_recovery.py','src/xds/favorable_systems.py','scripts/build_favorable_libraries.py',
            'src/xds/nonlinear_atmosphere.py','src/xds/observing_contamination.py','src/xds/orbit_search.py',
            'src/xds/local_spline_atmosphere.py','src/xds/fast_orbit_bank.py',
            'scripts/observing_contamination_pilot.py',f'outputs/favorable_{system.name}_fast.npz',
            'scripts/compress_favorable_libraries.py',f'docs/favorable_{system.name}_validation.json',
            'data/observing/skycalc_paranal.csv','data/observing/phoenix_5700_4p5.csv']:
            h.update((root/name).read_bytes())
        assert h.hexdigest()==config['fingerprint'],'source or physical library changed'
        for budget in ['8m_K6','8m_K3']:
            for stream,families,n in [('calibration',['atmosphere','stellar','telluric','combined'],config['n_calibration']),
                ('validation',['atmosphere','stellar','telluric','combined'],config['n_validation']),
                ('injection',['clean_fixed','combined_fixed','combined_random'],config['n_injections'])]:
                for family in families:
                    assert len([r for r in rows if r['system']==system.name and r['budget']==budget and r['stream']==stream and r['family']==family])==n
        information+=read(root/f'docs/favorable_{system.name}_information.csv')
    def info(system,budget):return next(r for r in information if r['system']==system.name and r['budget']==budget)
    checks=dict(searches=len(rows),underlying_paired_realizations=len(rows)//2,
        seed_refinements_without_reported_convergence=sum(int(r['refinement_failures']) for r in rows),
        seed_refinements=3*len(rows),maximum_null_start_spread=max(float(r['null_start_spread']) for r in rows),
        n_null_spreads_above_0p001=sum(float(r['null_start_spread'])>1e-3 for r in rows),
        numpy_version=np.__version__,scipy_version=scipy.__version__)
    (root/f'docs/favorable_{tag}_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    source_files=list((root/'src/xds').glob('*.py'))+[root/f'scripts/{n}.py' for n in
        ['build_favorable_libraries','compress_favorable_libraries','favorable_recovery','validate_favorable_libraries',
         'audit_favorable_interpolation','audit_favorable_score','plot_favorable_pilot','summarize_favorable_pilot']]
    manifest=dict(procedure_fingerprints={s.name:c['fingerprint'] for s,c in zip(SYSTEMS,configs)},
        source_sha256={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files},
        accelerated_library_sha256={s.name:hashlib.sha256((root/f'outputs/favorable_{s.name}_fast.npz').read_bytes()).hexdigest() for s in SYSTEMS})
    (root/f'docs/favorable_{tag}_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    text=['# Bright hosts, low gravity and large companions: conditional EXOVEL pilot','',
        '## Main interpretation','',
        'This pilot tests three explicitly synthetic systems under count-based noise and independently calibrated false alarms. It is not a new population search, an occurrence prediction, or a forecast for the actual Kepler-1625 system. Candidate Kepler-1625 b-i motivates a Neptune-scale radius only; its debated status and inferred system properties are not adopted as known input values.','',
        '**The calculation isolates the atmospheric shadow in a prescribed planetary rest frame and centre track. It is not a complete massive-companion detection forecast.** Finite companion mass enters the relative Keplerian period; the planetary reflex signal is quantified but not injected/recovered as an additional discovery channel. This qualification is especially important for the largest case.','',
        '## Systems and instantaneous physical checks','',
        'All hosts are synthetic solar-type stars (solar mass/radius, 5700 K spectrum), with circular 30-day planetary orbits and a four-hour fully stellar-backed observing window. The atmospheric reference is 640 K, cloud-free H/He, CO mixing ratio 1e-4 and a 1 mbar reference pressure. The orbit is aligned and circular, projected spin is equator-on, and a=3 Rp. Changing low gravity and satellite radius also changes the spin and orbital dynamics: this is a joint favorable comparison, not a factorial causal estimate.','',
        '| System | Mp [Mj] | Rp [Rj] | Moon radius [Re] | Moon mass [Mj] | Mm/Mp | g [m/s2] | H [km] | Period [h] |',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for s in SYSTEMS:
        d=s.diagnostics();text.append(f"| {s.name} | {s.planet_mass_mj:.2f} | {s.planet_radius_rj:.2f} | {s.moon_radius_re:g} | {s.moon_mass_mj:.5f} | {d['mass_ratio']:.4f} | {s.gravity:.2f} | {s.scale_height:.1f} | {d['period_hours']:.2f} |")
    text.extend(['',
        'Moon masses follow the declared bulk densities (3 g/cm3 for the Earth-radius body, 1 g/cm3 for the larger companions), not a radius-to-mass inference from Kepler-1625. The 4 Re case is therefore about 11.6 Earth masses, not an assumed measured Neptune mass. Reference rotation is 12 km/s; both low-g cases use 6 km/s. Spin/critical-spin squared is about 0.11--0.13, not beyond breakup, but rotational flattening and latitude-dependent effective gravity are still absent.','',
        'Every injection passes collision, fluid-Roche, both-body Roche-lobe, atmospheric-domain and conservative 0.35-Hill screens. These instantaneous checks are NOT proof of formation, age-dependent radius, atmospheric retention, long-term stability or tidal survival. The period search respects each case\'s own limits and uses Mp+Mm rather than a test-particle mass.','',
        '| System | Search separation [Rp] | Planet reflex semi-amplitude [km/s] | Planet displacement [Rp] | Pmoon / 4 h |',
        '| --- | ---: | ---: | ---: | ---: |'])
    for s in SYSTEMS:
        d=s.diagnostics();text.append(f"| {s.name} | {d['min_separation_rp']:.3f}--{d['max_separation_rp']:.3f} | {d['reflex_velocity_semiamplitude_km_s']:.3f} | {d['reflex_displacement_rp']:.3f} | {d['period_hours']/4:.2f} |")
    text.extend(['',
        'The largest companion has Mm/Mp~0.15, a reflex velocity around 1.4 km/s and a centre displacement around 0.38 Rp. These are NOT negligible. Unknown reflex correction, a joint photodynamical ephemeris, the companion\'s own stellar transit/stellar RM and its atmospheric/emission spectrum must be included before interpreting this as a real binary-planet observation. Here an opaque effective lunar disk and a known planetary frame isolate the specific EXOVEL component.','',
        '## Recomputed signal, not an amplitude multiplier','',
        'The libraries recompute LTE CO Voigt opacity, abundance saturation, slant columns, angular/radial blocked fractions, stellar continuum weighting, Doppler shifts, the R=100000 LSF and five-minute exposure averages. Spherical hydrostatic pressure and g(r) replace a constant-g extrapolation over the extended atmosphere. The local Gaussian slant-column approximation and the prescribed isothermal/CO chemistry remain model assumptions. No artificial line count, amplified lunar template or divided-noise control is used.','',
        'Numerical choices are 72 radial cells with four-point profile averaging, 480 azimuths, 257 projected lunar positions and 16 exposure nodes. Direct uncompressed off-grid spectra are checked against the reused 128-column spectral basis. Independent radial, combined angular/radial/time and outer-boundary refinements pass the fixed gates: map error <0.1 actual-noise units and shadow relative changes <2%. The actual changes are tabulated in the validation JSON files and shown in the numerical figure.','',
        'The molecular shadow operator is accelerated using physical-node eigenspaces with squared tails <=1e-12, followed by direct-spectrum revalidation. Atmospheric local-support splines are algebraically equivalent to the previous cardinal evaluator; full-grid vectorized scores are checked against the original scatter implementation. These are computational changes, not selection or physical signal gains.','',
        '## Photon budget and local information','',
        'The same 8 m / 49 m2, 8% efficiency, physical PHOENIX/SkyCalc, photon/sky/thermal/dark/read model is used for K=6 and K=3. A 12900 e linearity screen, peak/mean pixel factor 2, supported DITs, 2 s/read overhead and 30 s/nod allocation determine the schedule BEFORE outcomes. A one-hour shared reference contributes the exact I+11^T/12 time covariance. The efficiencies, PSF/extraction and overheads remain scenario assumptions, not a certified ETC forecast.','',
        '| Brightness | DIT [s] | Reads | Live time / cadence [s] | Peak e/pixel/read | Median bin noise [ppm] |',
        '| --- | ---: | ---: | ---: | ---: | ---: |'])
    for budget in ['8m_K6','8m_K3']:
        r=info(SYSTEMS[0],budget);text.append(f"| {budget} | {float(r['dit_seconds']):g} | {r['reads_per_exposure']} | {float(r['live_seconds']):g} | {float(r['peak_e_per_pixel_read']):.0f} | {float(r['sigma_median_ppm']):.1f} |")
    text.extend(['',
        'Brightness gains are therefore limited by detector duty cycle: K=3 gains about 3, rather than the ideal fixed-exposure factor 3.98, in local S/N. A 39 m/K3 extrapolation with this same detector configuration has no supported linear DIT and is not credited as a feasible gain. We do not invent a faster readout or a spatial-spreading mode.','',
        '| System | Intrinsic peak [ppm] | Full residual norm, K3 | Local kinematic norm, K6 | Local kinematic norm, K3 |',
        '| --- | ---: | ---: | ---: | ---: |'])
    for s in SYSTEMS:
        a=info(s,'8m_K6');b=info(s,'8m_K3')
        text.append(f"| {s.name} | {float(b['peak_physical_ppm']):.2f} | {float(b['full_signal_norm']):.3f} | {float(a['known_orbit_kinematic_norm']):.3f} | {float(b['known_orbit_kinematic_norm']):.3f} |")
    largest=info(SYSTEMS[-1],'8m_K3');reference=info(SYSTEMS[0],'8m_K3')
    noise_requirement=float(largest['sigma_median_ppm'])*float(largest['known_orbit_kinematic_norm'])/5
    removed_information=1-(float(largest['known_orbit_kinematic_norm'])/float(largest['full_signal_norm']))**2
    def flags_for(family):
        return ', '.join(next(r['flags']+'/'+r['n'] for r in rates if r['system']==s.name and
            r['budget']=='8m_K3' and r['stream']=='injection' and r['family']==family and r['calibration']=='robust') for s in SYSTEMS)
    text.extend(['',
        'These norms are physical model separations at a reference atmosphere and a geometrically predeclared favorable phase, NOT discovery significance, expected recovery at random phase or a calibrated p-value. The kinematic norm projects out the local atmospheric Jacobian, so a large peak need not carry uniquely lunar information. The fixed phase places the lunar centre at Rp+5H at mid-transit; it is not chosen by maximizing the score.','',
        f"The largest case increases the local kinematic norm by {float(largest['known_orbit_kinematic_norm'])/float(reference['known_orbit_kinematic_norm']):.1f} relative to this pilot's reference, but remains below 5. Holding this band, geometry and spectral noise shape fixed, a local norm of 5 would require a median noise near {noise_requirement:.0f} ppm. That is a noise-equivalent requirement, NOT a realizable exposure prescription or five-sigma threshold.",'',
        f"For that case, the full norm {float(largest['full_signal_norm']):.2f} becomes {float(largest['known_orbit_kinematic_norm']):.2f} after the atmospheric tangent projection. About {100*removed_information:.1f}% of its squared noise-weighted norm lies in the local atmospheric nuisance subspace. This is model degeneracy, NOT a loss of photons or an attenuation of the physical moon signal.",'',
        '## Independent calibration and recovery','',
        f"There are {len(rows)} searches over {len(rows)//2} underlying paired realizations. Each system/brightness condition has 64 null calibrations per family, 32 independent validation nulls per family, and 24 injections per group. K=3 and K=6 are paired, not independent duplicate observations. All three systems and every random-phase injection remain in the results; no favorable outcome selects the sample.",'',
        'The protected reduction uses six fixed spectral nuisance directions, just as in the preceding observing pilot. Stellar residual depth is recomputed for each planet radius. Atmospheric fitting uses five temporal controls (30 parameters) for every case; this differs from the preceding three-control experiment. The 73x1024 period/phase bank and three local refinements remain. The reported statistic is the maximum bounded efficient-score gain, not a globally optimized nonlinear LRT.','',
        'For each condition we compare atmosphere-only calibration with the maximum empirical p over atmosphere/stellar/telluric/combined null families. p=(1+count[Tnull>=Tobs])/65, diagnostic alpha=0.05; minimum p=1/65, never zero. Neither this sample nor its p resolution permits a five-sigma discovery claim. Calibration is conditional on the fixed host, spin, radius, observing setup and represented contaminant distributions. It does not include a search over companion radius or a survey-wide choice among all configurations.',''])
    for budget in ['8m_K6','8m_K3']:
        text.extend([f'### {budget}','','False candidates in independent no-moon validation, all-null calibration.','',
            '| System | Atmospheric controls | Stellar | Telluric | Combined |',
            '| --- | ---: | ---: | ---: | ---: |'])
        for s in SYSTEMS:
            numbers=[next(r['flags']+'/'+r['n'] for r in rates if r['system']==s.name and r['budget']==budget and r['stream']=='validation' and r['family']==f and r['calibration']=='robust') for f in ['atmosphere','stellar','telluric','combined']]
            text.append('| '+s.name+' | '+' | '.join(numbers)+' |')
        text.extend(['','Injection candidate flags, all-null calibration; these are NOT correct-orbit recoveries.','',
            '| System | No added stellar/telluric, fixed phase | Combined, fixed phase | Combined, uniform phase |',
            '| --- | ---: | ---: | ---: |'])
        for s in SYSTEMS:
            numbers=[next(r['flags']+'/'+r['n'] for r in rates if r['system']==s.name and r['budget']==budget and r['stream']=='injection' and r['family']==f and r['calibration']=='robust') for f in ['clean_fixed','combined_fixed','combined_random']]
            text.append('| '+s.name+' | '+' | '.join(numbers)+' |')
        text.append('')
    upper=100*binomial_interval(0,32)[1]
    text.extend([f'Zero flags among 32 nulls still has a 95% upper bound of {upper:.1f}%. Exact binomial intervals accompany every rate in the numerical table and figure. Candidate fractions must be compared with the corresponding null rates; maxima are not confidence regions for period or phase.','',
        f"There were {checks['seed_refinements_without_reported_convergence']} seed refinements without reported convergence out of {checks['seed_refinements']}; the best computed value/grid fallback is retained identically in calibration and testing. No failed seed is dropped. The maximum difference between nonlinear-null starts is {checks['maximum_null_start_spread']:.4g} in chi2, with {checks['n_null_spreads_above_0p001']} cases above 1e-3. This is a calibrated finite algorithm, not proof of a continuous global maximum.",'',
        '## What this does and does not establish','',
        f"The completed trial does not demonstrate high recovery in the count-based scenarios. At K=3, the three combined-contamination fixed-phase groups produce respectively {flags_for('combined_fixed')} all-null candidate flags. In the groups without added stellar/telluric residuals they produce {flags_for('clean_fixed')}. These small candidate fractions do not establish a clear excess above the represented false-candidate rates; no successful orbital population can be inferred from the selected maxima.",'',
        'Low gravity and a larger opaque companion can substantially increase the intrinsic missing-absorption signal. That does not imply an equally large gain after fitting temperature, CO abundance and wind, nor after paying the unknown-orbit search penalty. Brightness also strengthens the statistical importance of fixed fractional stellar/telluric residuals. Thus favorable peak depths or local Fisher norms cannot replace calibrated injection/recovery.','',
        'Before another population sweep, use recovery probability at a controlled false-alarm level, marginalized over phase, and specify an achievable instrument/target combination. A target forecast for a Neptune-scale companion additionally needs its full stellar/atmospheric transit, an uncertain reflex/centre trajectory, radius/mass/spin uncertainty and long-term dynamical/thermal consistency. The present planet-frame experiment is an upper-level conditional component test, not evidence that those omissions are harmless.','',
        'The inherited observing surrogate adds normalized residuals after instrumental binning rather than multiplying all high-resolution spectra before the LSF. PHOENIX surface flux is a local-profile surrogate, not a full mu-resolved CLV/spot model; residual amplitudes are sensitivity hypotheses, not measured pipeline accuracy. Shared-reference photon covariance is included, but arbitrary reference systematics are not. These limits remain even if an injection happens to be flagged.','',
        '## Referee-response wording','',
        'We extended the controlled recovery tests to three explicitly synthetic bright-host configurations, including lower-gravity giant planets and sub-Neptune/Neptune-scale opaque companions. We recalculated molecular opacity, hydrostatic columns and lunar blocking geometry, retained finite companion mass in the relative period, and checked numerical convergence against direct spectra. The brighter-star scenarios include detector linearity, duty cycle and finite-reference noise, rather than an artificial reduction of the noise. Period and phase remain unknown in the search; independent stellar/telluric/atmospheric controls calibrate the false-alarm rate separately for each condition. We report candidate-flag fractions separately from orbital recovery and local information. These are conditional planetary-frame tests, not forecasts for Kepler-1625 b-i; in particular, the non-negligible reflex motion and the large companion\'s own transmission/stellar occultation require a joint model before target-specific claims.','',
        '## Reproduction and assets','',
        'See `favorable_pilot_protocol.md`, the README commands, the three frozen configs and the manifest. Numerical outputs include system properties, physical/noise information, calibration maxima, decisions, rates with confidence intervals, numerical checks and source/library hashes. The original population selections were not modified.','',
        f'- `outputs/favorable_{tag}_physics.png/pdf`: gravity/scale height, detector budget, full versus kinematic information, reflex scales.',
        f'- `outputs/favorable_{tag}_numerics.png/pdf`: direct spectral and mesh/domain checks.',
        f'- `outputs/favorable_{tag}_maps.png/pdf`: intrinsic shadows at a common CO line; independent physical color scales.',
        f'- `outputs/favorable_{tag}_recovery.png/pdf`: held-out false alarms and injection flags with exact intervals.',
        f'- `outputs/favorable_{tag}_null_tails.png/pdf`: search-maximum tails at K=3; horizontal0.05 is diagnostic.',
        f'- `outputs/favorable_{tag}_orbits.png/pdf`: period/phase estimator errors, not posterior regions.','',
        'Candidate context: [Teachey & Kipping2018](https://arxiv.org/abs/1810.02362), [Heller & Hippke2023/2024](https://arxiv.org/abs/2312.03786), [Kipping et al.2024 reply](https://arxiv.org/abs/2401.10333). Observing sources and model provenance are in `data/observing/README.md` and the preceding observing report.',''])
    (root/'docs/favorable_pilot_report.md').write_text('\n'.join(text))
    print('VERIFIED',len(rows),'searches; report written',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--tag',default='pilot');main(parser.parse_args().tag)
