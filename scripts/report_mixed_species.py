"""Figures and referee working report for the fixed mixed-atmosphere test."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


MODES=['linear','log_inverse_T']
CASES=[('CH4_only','independent_abundances'),('mixed','linked_composition'),
       ('mixed','independent_abundances'),('mixed','tracer_contrasts')]
LABELS=[r'CH$_4$ only','Mixture\nlinked abundances','Mixture\nfree abundances','Mixture\ntracer contrasts']
METRICS=['protected_norm','kinematic_norm','depth_orthogonal_norm']


def read(root,name):
    with (root/'docs'/name).open() as stream:return list(csv.DictReader(stream))


def main():
    root=Path(__file__).resolve().parents[1]
    tables={mode:read(root,f'mixed_species_diagnostics_{mode}.csv') for mode in MODES}
    rows=tables['linear'];audit=json.loads((root/'docs/mixed_species_numerical_audit.json').read_text())
    water=read(root,'mixed_species_water_controls.csv')
    for mode,table in tables.items():
        assert len(table)==4
        for row,case in zip(table,CASES):
            assert (row['case'],row['uncertainty'])==case
            assert float(row['temperature'])==666. and float(row['magnitude'])==4.
            assert row['valid']=='True' and int(row['retained_bins'])==9189
            assert int(row['atmospheric_rank'])<=int(row['requested_columns'])
            values=[float(row[m]) for m in METRICS]
            assert values[0]>=values[1]>=values[2]>=0
        for metric in METRICS[1:]:
            values=[float(row[metric]) for row in table[1:]]
            assert np.all(np.diff(values)<=1e-8)
        previous=[r for r in read(root,'ch4_opacity_local_information.csv') if
                  r['opacity']=='Hargreaves_pRT' and r['interpolation']==mode and float(r['temperature'])==666.][0]
        assert abs(float(table[0]['depth_orthogonal_norm'])/float(previous['depth_orthogonal_norm'])-1)<1e-8
        operator=json.loads((root/f'docs/mixed_species_operator_{mode}.json').read_text())
        assert operator['CH4_only_max_absolute_field_difference']<1e-12
    assert audit['numerical_gate_passed']
    # Do not silently regenerate or reinterpret either frozen predecessor.
    for name in ['species_screen_run_manifest.json','ch4_opacity_run_manifest.json']:
        previous=json.loads((root/'docs'/name).read_text())
        for path,digest in previous['files'].items():
            if hashlib.sha256((root/path).read_bytes()).hexdigest()!=digest:
                raise RuntimeError(f'predecessor changed: {path}')
    water_meta=json.loads((root/'docs/mixed_species_water_reference.json').read_text())
    if hashlib.sha256((root/water_meta['crop']).read_bytes()).hexdigest()!=water_meta['crop_sha256']:
        raise RuntimeError('water crop changed')
    nominal=np.load(root/'outputs/mixed_species_nominal_linear.npz')
    coverage=json.loads((root/'data/screening/crires_coverage.json').read_text())['settings']['K2148']['intervals']
    slices=[];start=0
    for interval in coverage:
        n=int(np.floor(80000*np.log(interval['upper_nm']/interval['lower_nm'])))
        slices.append(slice(start,start+n));start+=n
    assert start==len(nominal['wavelength'])
    plt.rcParams.update({'font.size':11,'axes.titlesize':13,'axes.labelsize':12,'pdf.fonttype':42,'savefig.dpi':190})
    colors=['#196f9b','#cd7b24','#568e49']
    def save(fig,name):
        for extension in ['png','pdf']:fig.savefig(root/f'outputs/{name}.{extension}',bbox_inches='tight')
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,4.7),constrained_layout=True)
    for k,(metric,label) in enumerate(zip(METRICS,['Fixed spectral controls','+ Atmospheric uncertainty','+ Free depth per exposure'])):
        ax.bar(np.arange(4)+(k-1)*.24,[float(r[metric]) for r in rows],.225,label=label,color=colors[k])
    ax.set_xticks(range(4),LABELS);ax.set_ylabel('Conditional noise-weighted signal norm')
    ax.set_title('666 K, K2148, K = 4: shared photons and self-consistent opacity')
    ax.set_ylim(0,7.5);ax.legend(fontsize=9,frameon=False,loc='upper left')
    ax.grid(axis='y',color='0.9');ax.set_axisbelow(True)
    save(fig,'mixed_species_information')

    fig,axes=plt.subplots(2,1,figsize=(10,7.3),constrained_layout=True)
    for k,(name,label,style) in enumerate([('CH4_only',r'CH$_4$ only','-'),('mixed','Correct opacity mixture','-'),
            ('incorrect_sum_of_saturated_species','Incorrect sum of saturated species','--')]):
        fields=nominal[name];absorption=fields[:2].sum(axis=0).mean(axis=0)*1e6
        for i,s in enumerate(slices):
            axes[0].plot(nominal['wavelength'][s],absorption[s],style,color=colors[k],lw=.85,
                         label=label if i==0 else None,rasterized=True)
        peak=fields[2:].sum(axis=0).max(axis=-1)*1e6
        axes[1].plot(nominal['time'],peak,style,color=colors[k],lw=1.7,label=label)
    axes[0].set_xlabel(r'Vacuum wavelength [$\mu$m]');axes[0].set_ylabel('Mean atmospheric absorption [ppm]')
    axes[0].set_title('Opacity must be combined before Beer-Lambert saturation')
    axes[0].legend(fontsize=9,frameon=False)
    axes[1].set_xlabel('Time [h]');axes[1].set_ylabel('Maximum spectral deficit [ppm]')
    axes[1].set_title('Same geometry and exposure averaging; no independent photon replicas')
    save(fig,'mixed_species_saturation')

    fig,axes=plt.subplots(1,2,figsize=(11,4.7),constrained_layout=True)
    for k,mode in enumerate(MODES):
        values=[float(r['depth_orthogonal_norm']) for r in tables[mode]]
        axes[0].bar(np.arange(4)+(k-.5)*.34,values,.32,color=colors[k],
                    label='Linear opacity / T' if k==0 else 'Log opacity / inverse T')
    axes[0].set_xticks(range(4),['CH4','Linked X','Free X','Tracer\ncontrasts'])
    axes[0].set_ylabel('Norm after atmospheric and depth projection')
    axes[0].set_title('Sensitivity to opacity interpolation')
    axes[0].set_ylim(0,2.8);axes[0].legend(fontsize=9,frameon=False)
    orders=sorted({int(r['order']) for r in water},reverse=True)
    for k,(key,label) in enumerate([
        ('interpolation_relative_l1','666 K: difference between interpolants'),
        ('held_out_700K_linear_relative_l1','Held-out 700 K: linear opacity'),
        ('held_out_700K_log_inverse_T_relative_l1','Held-out 700 K: log opacity / inverse T')]):
        values=[100*max(float(r[key]) for r in water if int(r['order'])==o) for o in orders]
        axes[1].plot(orders,values,'o-',color=colors[k],label=label)
    axes[1].set_xticks(orders);axes[1].invert_xaxis();axes[1].set_xlabel('Echelle order')
    axes[1].set_ylabel('Water opacity difference [% L1, max detector]')
    axes[1].set_title('Water temperature-grid controls')
    axes[1].legend(fontsize=8,frameon=False)
    save(fig,'mixed_species_interpolation')

    methane=float(rows[0]['depth_orthogonal_norm']);independent=float(rows[2]['depth_orthogonal_norm'])
    extended=float(rows[3]['depth_orthogonal_norm']);linked=float(rows[1]['depth_orthogonal_norm'])
    naive=nominal['incorrect_sum_of_saturated_species'];correct=nominal['mixed']
    peak_naive=float(naive[2:].sum(axis=0).max()*1e6);peak_correct=float(correct[2:].sum(axis=0).max()*1e6)
    interpolation={r['uncertainty'] if r['case']=='mixed' else 'CH4_only':
                   abs(float(a['depth_orthogonal_norm'])/float(r['depth_orthogonal_norm'])-1)
                   for r,a in zip(rows,tables['log_inverse_T'])}
    controls={key:dict(minimum=min(float(r[key]) for r in water),maximum=max(float(r[key]) for r in water))
              for key in water[0] if key not in ['order','detector']}
    lines=['# Mixed CH4/H2O/CO atmosphere at 666 K in K2148','',
        '## Main result','',
        f'The correct opacity mixture retains a final local norm of {independent:.3f}, compared with '
        f'{methane:.3f} for CH4 alone: a {100*(independent/methane-1):.1f}% increase in norm at the same photon budget. '
        f'The value remains {extended:.3f} when molecule-dependent wind and width contrasts are also allowed. '
        'This is a controlled local-information result, not a new detection significance, recovery fraction '
        'or false-alarm probability. No Monte Carlo trials or orbital/phase searches were added.','',
        '## Physical mixture and fixed assumptions','',
        'The abundance-weighted cross section and local absorption entering the transmission calculation are','',
        r'$$\kappa_{\rm mix}(v,P,T)=\sum_s X_s\,\sigma_s(v-u_s,P,T,\xi_s),\qquad '
        r'a_{\rm loc}=1-\exp[-N_{\rm gas}\kappa_{\rm mix}].$$','',
        'The sum is performed before Beer-Lambert saturation and before radial integration, '
        'rotational shifts, stellar/telluric weighting, instrumental convolution and detector binning. '
        'All species share the same atmospheric elements and blocking geometry. Baseline mole fractions '
        'are CH4=1e-4, H2O=5e-4 and CO=1e-4. The H/He mean molecular weight remains 2.3 under a '
        'trace-species approximation; abundances are not drawn from chemical equilibrium. '
        'A nonzero species-relative wind shifts its opacity before summation and saturation. '
        'The common bulk wind is applied by the unchanged translation of the total absorption profile.','',
        'The synthetic system is the previous low-gravity, large-companion pilot: Mp=0.25 MJ, '
        'Rp=1.4 RJ, equatorial rotation 6 km/s, companion radius 4 RE at 3 Rp, solar-radius host. '
        'It is not a Kepler-1625 forecast or the unique paper showcase. Spectroscopic and hydrostatic '
        'temperature is 666 K; the already validated geometric integration domain and contact phase '
        'are retained from the preceding pilot. Known planetary frame/centre motion is assumed. '
        'Companion atmosphere, its separate stellar transit and unknown reflex motion are not jointly fitted.','',
        'Retain the same 18 actual K2148 detector intervals/gaps, R=80000 Gaussian LSF, K=4 brightness, '
        '48 five-minute cadences, 162 s live integration per cadence and 12 reference exposures. '
        'The same 9189 bins survive stellar/telluric masking. The count/reference-noise model, '
        'fixed spectral-nuisance projection and photons are shared, not replicated per molecule.','',
        '## Sources and temperature caveat','',
        'CH4 uses the frozen public pRT Hargreaves/HITEMP R=1e6 opacity crop; CO uses the preceding '
        'ExoMol Li2015 LTE calculation. H2O now uses the public pRT POKAZATEL R=1e6 product, not '
        'the preceding standard-catalog water approximation. Only about 32 MB were extracted '
        'from the 4.68 GB water file by validated HTTP ranges. The crop retains 500/600/700/800 K '
        'and 1e-5/1e-4/1e-3 bar. URLs, supplied DOI/schema, source-content ETag and exact range/crop '
        'checksums are recorded in `mixed_species_water_reference.json`. No registered files or credentials '
        'were accessed. Source terms are retained separately from the software license.','',
        '**666 K is native for the nominal CH4 opacity, but not for H2O.** Water is interpolated '
        'between 600 and700 K; CH4 temperature derivatives also require off-node values. We compare '
        'linear opacity/T with log opacity/inverse-T interpolation for both tabulated molecules. '
        'Below each table minimum pressure the corresponding lowest-pressure spectrum is used; '
        'wavelength and temperature extrapolation are forbidden. Water and methane supplied thermal '
        'masses are 18 and16 amu, respectively; CO uses its prior molecular mass/broadening prescription. '
        'No new absolute completeness or independent experimental line-position validation is claimed.','',
        '## Independent atmospheric controls','',
        'Every parameter has separate responses on the two limbs with five coherent temporal controls. '
        'A single hydrostatic atmosphere has a common temperature per limb, rather than arbitrarily '
        'assigning independent kinetic temperatures to three co-spatial molecules. The primary '
        'model has three independent log abundances plus common temperature, wind and microturbulence: '
        '60 columns, versus 40 for CH4 alone. A linked-composition control retains a common abundance '
        'scale at fixed ratios (40 columns). A conservative extension adds water/CO wind and width '
        'contrasts relative to methane (100 columns); these allow tracer-dependent kinematics without '
        'duplicating a redundant common wind column. The three mixture subspaces are nested.','',
        'Finite-difference steps are 5 K, 0.05 in log abundance and 0.05 km/s in wind/width. '
        'Abundance perturbations change opacity, not independently added line spectra. Signal and '
        'all atmospheric derivatives use the same mixed opacity model. Columns are normalized before '
        'SVD with the previous 1e-8 relative cutoff. These are unbounded local tangent projections, '
        'not bounded nonlinear posteriors. A free coefficient of the mean total planetary line '
        'profile is additionally removed in every exposure.','',
        '| Case | Active atmospheric rank | Protected norm | + Atmosphere | + Free depth |',
        '|---|---:|---:|---:|---:|']
    names=['CH4 only','Mixture, linked composition','Mixture, independent abundances','Mixture, tracer contrasts']
    for name,row in zip(names,rows):
        lines.append(f'| {name} | {row["atmospheric_rank"]} | '+ ' | '.join(f'{float(row[m]):.3f}' for m in METRICS)+' |')
    lines += ['',
        f'Freeing molecular abundances reduces the final mixture norm by {100*(1-independent/linked):.2f}% '
        f'relative to linked composition. Independent tracer wind/width contrasts remove a further '
        f'{100*(1-extended/independent):.2f}%. The gain over CH4 survives these particular local controls, '
        'but the norms remain conditional on fixed geometry, phase and frame; a value near 2 is not '
        'a calibrated 2-sigma discovery or evidence for high orbital recovery.','',
        '## Why separate saturated spectra cannot be added','',
        'For two species, $A_{12}=A_1+A_2-A_1A_2$ before any geometric/instrumental averaging. '
        'The overlap term is lost if already saturated absorption spectra are summed. The explicitly '
        f'incorrect sum of three isolated spectra gives a peak lunar deficit of {peak_naive:.1f} ppm, '
        f'compared with {peak_correct:.1f} ppm for the correct opacity mixture. This is a negative '
        'control, not a competing physical model or an independent-photon S/N estimate. Peak values '
        'can occur at different wavelengths; they are not the maximum pointwise difference.','',
        '## Numerical and interpolation controls','',
        'The CH4-only limit reproduces the frozen hot-CH4 fields to better than 1e-12 absolute '
        'and its projected diagnostic to better than 1e-8 relatively. Pure/zero-opacity limits, '
        'species permutation, analytic overlap saturation, independent derivative construction, '
        'nested projections and delegation to the frozen integration operator are unit tested.','',
        'The full-mixture audit uses the preceding 0.1 noise-unit map and 2% derivative-step '
        'tolerances. Details are retained in `mixed_species_numerical_audit.json`.','']
    for row in audit['refinements']:
        lines.append(f'- {row["test"]}: reference change {row["reference_noise_norm"]:.3g} noise units; '
                     f'lunar change {row["moon_noise_norm"]:.3g}.')
    max_derivative=max(max(r[m] for m in ['kinematic_norm','depth_orthogonal_norm'])
                       for r in audit['halved_derivative_step_relative_changes'])
    lines += [f'- Halving all derivative steps: maximum relative projected-norm change {max_derivative:.3g}.','',
        f'Switching both tabulated molecules to the alternative temperature interpolant changes the '
        f'primary free-abundance mixture norm by {100*interpolation["independent_abundances"]:.3f}%, '
        f'and the tracer-contrast result by {100*interpolation["tracer_contrasts"]:.3f}%. This is '
        'interpolant sensitivity, not an error bound on the unknown true spectrum.','']
    for key,label in [('interpolation_relative_l1','Water at 666 K, difference between interpolants'),
                      ('held_out_700K_linear_relative_l1','Water held-out 700 K, linear'),
                      ('held_out_700K_log_inverse_T_relative_l1','Water held-out 700 K, log/inverse T'),
                      ('low_pressure_relative_l1','Water 1e-5 to1e-4 bar sensitivity')]:
        limits=controls[key]
        lines.append(f'- {label}: {100*limits["minimum"]:.3g}--{100*limits["maximum"]:.3g}% relative L1 across detectors.')
    lines += ['',
        'The held-out water test reconstructs 700 K using the adjacent retained 600 and800 K '
        'nodes. It is a wider gap than the nominal 600--700 K interpolation near 666 K, not '
        'a direct bound on the latter. Numerical convergence cannot establish spectroscopic accuracy.','',
        '## Decision before Monte Carlo','',
        'The mixed atmosphere is the appropriate next signal/null model; the modest local gain '
        'survives independently uncertain abundances and the tracer-kinematics control in this '
        'fixed example. Do not sum old single-species S/N values or reuse the CO-only/CH4-only '
        'false-alarm thresholds. A subsequent recovery, if undertaken, should be a small '
        'matched mixed-opacity experiment with free period/phase and a fresh null calibration, '
        'carrying the temperature-interpolation and previously identified contamination '
        'uncertainties. These diagnostics do not justify a large population search or a '
        'target-specific detection forecast. No such recovery is included in this change.','',
        '## Figures','',
        '![Mixture information and independent uncertainty](../outputs/mixed_species_information.png)','',
        '![Saturation and physical spectral/temporal deficits](../outputs/mixed_species_saturation.png)','',
        '![Interpolation sensitivity and water source checks](../outputs/mixed_species_interpolation.png)','',
        '## Sources and reproducibility','',
        '- [Official pRT opacity sources and public access](https://petitradtrans.readthedocs.io/en/latest/content/available_opacities.html).',
        '- [POKAZATEL water line list](https://doi.org/10.1093/mnras/sty1877).',
        '- [CH4 hot-list reference](https://doi.org/10.3847/1538-4365/ab7a1a).',
        '- [Preceding CH4 validation](ch4_opacity_validation_report.md).','',
        'The two `mixed_species_diagnostics_*.csv` files carry all eight local projections. '
        'Raw public opacity crops and map caches remain local/ignored; versioned manifests pin '
        'their content. `mixed_species_run_manifest.json` pins code, prior frozen reports, geometry '
        'and numerical outputs. No predecessor source or result was overwritten.','']
    (root/'docs/mixed_species_report.md').write_text('\n'.join(lines))
    files=[root/'scripts'/name for name in ['fetch_mixed_opacity_inputs.py','mixed_species_core.py',
           'diagnose_mixed_species.py','audit_mixed_species.py','report_mixed_species.py']]
    files+=sorted((root/'src/xds').glob('*.py'))
    files+=sorted(p for p in (root/'docs').glob('mixed_species_*') if p.suffix in ['.json','.csv'] and p.name!='mixed_species_run_manifest.json')
    files += [root/'docs/ch4_opacity_run_manifest.json',root/'docs/species_screen_run_manifest.json',
              root/'outputs/multiband_cache/validation/geometry.npz']
    manifest=dict(new_Monte_Carlo_trials=0,new_false_alarm_trials=0,temperature=666.,
        numerical_gate_passed=True,all_species_nominal_temperature_native=False,
        absolute_completeness_passed=False,line_positions_validated=False,
        independent_norm_gain=independent/methane-1,tracer_norm_gain=extended/methane-1,
        final_norm_interpolation_sensitivity=interpolation,water_controls=controls,
        files={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (root/'docs/mixed_species_run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Eight mixed/single local diagnostics verified; three PNG/PDF figures and report written; no Monte Carlo.',flush=True)


if __name__=='__main__':main()
