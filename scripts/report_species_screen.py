"""Summarise the fixed local screen without launching any recovery trials."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


SETTINGS = ['H1567', 'K2148']
SPECIES = ['CO', 'H2O', 'CH4']
METRICS = ['protected_norm', 'kinematic_norm', 'depth_orthogonal_norm']
CASES = [(640., 1., 0.), (640., 1/3, 0.), (640., 3., 0.),
         (560., 1., 0.), (720., 1., 0.), (640., 1., -30.), (640., 1., 30.)]


def load_rows(root):
    tables = {}
    for setting in SETTINGS:
        for species in SPECIES:
            path = root/f'docs/species_screen_{setting}_{species}_grid.csv'
            with path.open() as stream:
                rows = list(csv.DictReader(stream))
            full = [r for r in rows if r['window'] == 'full_setting']
            assert len(full) == 7
            ordered = []
            for case in CASES:
                selected = [r for r in full if np.allclose(
                    [float(r[k]) for k in ['temperature', 'abundance_factor', 'offset_km_s']], case)]
                assert len(selected) == 1
                row = selected[0]
                assert row['species'] == species and row['setting'] == setting
                assert row['valid'] == 'True' and float(row['magnitude']) == 4.
                values = [float(row[k]) for k in METRICS]
                assert np.all(np.isfinite(values)) and values[0] >= values[1] >= values[2] >= 0
                ordered.append(row)
            assert len(rows) == 7 + int((setting, species) == ('H1567', 'CO'))
            tables[setting, species] = ordered
    return tables


def main():
    root = Path(__file__).resolve().parents[1]
    tables = load_rows(root)
    coverage = json.loads((root/'data/screening/crires_coverage.json').read_text())
    audit = json.loads((root/'docs/species_screen_numerical_audit.json').read_text())
    assert audit['passed'] and not audit['hot_line_completeness_passed']
    inputs = json.loads((root/'docs/species_screen_inputs.json').read_text())
    for name, metadata in inputs['files'].items():
        raw = (root/'data/screening/raw'/name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != metadata['sha256']:
            raise RuntimeError(f'input snapshot differs: {name}')
    from species_screen_core import hitran_table
    for species, expected in [('H2O', 25640), ('CH4', 91695)]:
        table = hitran_table(sorted((root/'data/screening/raw').glob(f'{species}_*.par')))
        if len(table) != expected or np.any(table[:,5] < 0):
            raise RuntimeError('line count or temperature-rescaling input differs')
    plt.rcParams.update({'font.size': 11, 'axes.titlesize': 13, 'axes.labelsize': 12,
                         'savefig.dpi': 190, 'pdf.fonttype': 42, 'ps.fonttype': 42})
    out = root/'outputs'

    def save(fig, name):
        for suffix in ['png', 'pdf']:
            fig.savefig(out/f'{name}.{suffix}', bbox_inches='tight')
        plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(10, 5.3), constrained_layout=True)
    colors = ['#196f9b', '#d48324', '#658b44']
    for ax, setting in zip(axes, SETTINGS):
        intervals = coverage['settings'][setting]['intervals']
        orders = sorted({i['order'] for i in intervals}, reverse=True)
        for i in intervals:
            y = orders.index(i['order'])
            ax.plot(np.array([i['lower_nm'], i['upper_nm']])/1000, [y, y],
                    color=colors[i['detector']-1], lw=7, solid_capstyle='butt')
        ax.set_yticks(range(len(orders)), orders)
        ax.set_ylabel('Echelle order')
        ax.set_title(f'{setting}: separate observing setting')
        ax.grid(axis='x', color='0.9')
        ax.set_axisbelow(True)
        ax.set_xlabel(r'Vacuum wavelength [$\mu$m]')
        if setting == 'H1567':
            ax.axvline(1.56535, color='0.25', ls='--', lw=1)
            ax.text(1.569, .15, r'CO 1.565 $\mu$m', fontsize=10)
            ax.legend(handles=[Line2D([0], [0], color=c, lw=5, label=f'Detector {i+1}')
                               for i, c in enumerate(colors)], loc='upper left', fontsize=9)
    save(fig, 'species_screen_coverage')

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True, constrained_layout=True)
    labels = ['Fixed spectral nuisances removed', '+ Atmospheric uncertainty', '+ Free depth per exposure']
    for ax, setting in zip(axes, SETTINGS):
        for k, (metric, label, color) in enumerate(zip(METRICS, labels, colors)):
            values = [float(tables[setting, s][0][metric]) for s in SPECIES]
            ax.bar(np.arange(3)+(k-1)*.25, values, .23, color=color, label=label)
        ax.set_xticks(range(3), ['CO', r'H$_2$O', r'CH$_4$'])
        ax.set_title(f'{setting}: baseline, K = 4')
        ax.set_ylim(0, 5.9)
        ax.grid(axis='y', color='0.9')
        ax.set_axisbelow(True)
    axes[0].set_ylabel('Conditional noise-weighted signal norm')
    axes[0].legend(fontsize=8, loc='upper left', frameon=False)
    save(fig, 'species_screen_information')

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), constrained_layout=True)
    maximum = max(float(r['depth_orthogonal_norm']) for rows in tables.values() for r in rows)
    for ax, setting in zip(axes, SETTINGS):
        a = np.array([[float(r['depth_orthogonal_norm']) for r in tables[setting, s]] for s in SPECIES])
        im = ax.imshow(a, aspect='auto', vmin=0, vmax=maximum, cmap='viridis')
        ax.set_yticks(range(3), ['CO', r'H$_2$O', r'CH$_4$'])
        ax.set_xticks(range(7), ['Base', 'X/3', '3X', '560 K', '720 K', '-30', '+30'])
        ax.set_xlabel('One change at a time; last two columns: offset [km/s]')
        ax.set_title(f'{setting}: atmospheric + depth projection')
        for i in range(3):
            for j in range(7):
                ax.text(j, i, f'{a[i,j]:.2f}', ha='center', va='center',
                        color='black' if a[i,j] > maximum*.65 else 'white', fontsize=10)
    fig.colorbar(im, ax=axes, label='Conditional noise-weighted signal norm', shrink=.85)
    save(fig, 'species_screen_sensitivity')

    lines = ['# Molecular coverage screen: decision before further Monte Carlo', '',
        '## Scope and decision', '',
        'We evaluated 43 deterministic local diagnostics, not new recovery or false-alarm trials. '
        'The baseline uses the same synthetic low-gravity, large-companion system as the preceding pilot. '
        'K2148 with CH4 is the first candidate for spectroscopic validation; H2O is a useful alternative. '
        'The CO head near 1.565 microns does not justify a new recovery campaign in this configuration. '
        '**No new Monte Carlo is authorized by this screen alone.**', '',
        '## What is being measured', '',
        'Let s be the moon-induced spectrum, P the per-exposure spectral-nuisance projection, '
        'and W the count/reference-noise whitening operator. The protected norm is ||WP s||. '
        'The atmospheric norm additionally projects away the local Jacobian of temperature, '
        'log abundance, signed wind and microturbulent width on each of two limbs, with five '
        'coherent temporal controls (40 active columns). The final norm also removes a free '
        'coefficient of the mean planetary line profile in every exposure, before fitting the '
        'remaining atmospheric Jacobian. This distinguishes velocity/shape information from '
        'a scalar change in line depth. It does not establish unique lunar attribution.', '',
        'These dimensionless norms are conditional on the known orbit, phase, planetary frame '
        'and centre track. They are neither calibrated detection significances nor empirical '
        'false-alarm probabilities. Atmospheric derivatives define an unbounded local tangent '
        'space, not a bounded nonlinear retrieval. No molecular line-position uncertainty, '
        'vertical gradients, clouds, continuum absorption or chemical-equilibrium prior is fitted.', '',
        '## Results at K = 4', '',
        '| Setting | Species | Protected norm | + Atmosphere | + Free depth | Depth-orthogonal OAT range |',
        '|---|---|---:|---:|---:|---:|']
    for setting in SETTINGS:
        for species in SPECIES:
            rows = tables[setting, species];b = rows[0]
            values = [float(r['depth_orthogonal_norm']) for r in rows]
            lines.append(f'| {setting} | {species} | '+ ' | '.join(f'{float(b[k]):.3f}' for k in METRICS)
                         + f' | {min(values):.3f}--{max(values):.3f} |')
    lines += ['', 'The ranges span seven one-factor-at-a-time cases, not percentiles or joint uncertainty bounds: '
        'the 640 K baseline; abundance divided/multiplied by three; 560 and 720 K; and common '
        'stellar/planetary log-wavenumber shifts of -30 and +30 km/s relative to fixed tellurics. '
        'Baseline abundances are CO=1e-4, H2O=5e-4 and CH4=1e-4. Positive offset here increases '
        'log wavenumber; it is not the usual positive-receding radial-velocity convention. '
        'Offsets are fixed during the four-hour window, not a time-dependent BERV curve.', '',
        'CH4/K2148 retains 1.666/5.024 = 33% of the protected norm after both projections '
        '(11% of its squared norm). Thus stronger opacity is not all independent kinematic '
        'information. Its 1.036--2.331 depth-orthogonal range exceeds CO/K2148 in corresponding '
        'OAT cases, but does not establish recoverability. H2O is comparable between H and K; '
        'CH4 is stronger in K than H for every corresponding case tested.', '',
        'For CO alone, restricting H1567 to 1.55--1.58 microns gives a baseline depth-orthogonal '
        'norm of 0.0432, compared with 0.0456 over the full H setting. Inclusion of the head '
        'therefore captures most of the weak H-band CO information, without making it competitive '
        'with the K-band alternatives. This is a fixed-window comparison, not an optimized subset.', '',
        'Each species is simulated separately as a trace constituent of H/He. These are alternative '
        'atmospheres sharing the same photons, not independent replicas whose norms can be added. '
        'A mixed-opacity model with independently uncertain abundances is required before combining species.', '',
        '## Instrumental feasibility and adopted system', '',
        'H1567 contains 21 non-vignetted detector intervals spanning 1.468933--1.779939 microns; '
        'K2148 contains 18 spanning 1.972256--2.452223 microns. Chip and order gaps are retained. '
        'These are two alternative CRIRES+ settings, not simultaneous H/K/M arms. '
        'The CO head is inside detector 2 of order 36 in H1567 (1.561942--1.572073 microns). '
        'Coverage was exported from ESO-254264 P116.1 Table 20; the ESO index states that this '
        'manual also applies to P117/P118. R=80000 and a Gaussian LSF are working assumptions, '
        'not a measured LSF or an approved exposure-time-calculator prediction.', '',
        'The count model retains 49 m2 collecting area, 8% total efficiency, ten pixels per '
        'resolution bin, 12 e read noise and a 12900 e/pixel linearity ceiling. A 300 s cadence '
        'includes 2 s/read and 30 s/nod. At K=4 both settings select DIT=3 s, 54 reads and '
        '162 s live integration per cadence (54% duty cycle). Median retained-bin errors are '
        '629 ppm in H and 773 ppm in K. At K=3 H fails this particular extraction/peak-pixel '
        'model even at DIT=1.427 s (13232 e/pixel); K passes (9726 e/pixel, 111 s live). '
        'This is not a universal brightness limit: PSF, slit and extraction assumptions require '
        'target-specific verification. K=4 is used for a common valid comparison, not a brighter '
        'optimized comparison selected after seeing the molecular result.', '',
        'The host is a synthetic 5700 K solar-radius star. The planet has Mp=0.25 MJ, Rp=1.4 RJ, '
        'T=640 K and v_eq=6 km/s on a 30-day orbit. The companion has Rm=4 RE, density 1 g/cm3 '
        'and a=3 Rp, giving a relative period of about 47.7 h and a mass ratio near 0.15. '
        'This massive-companion example is not a Kepler-1625 forecast. Its reflex motion, '
        'own stellar transit and atmosphere are not inferred jointly here. Instantaneous '
        'Roche/Hill checks do not establish long-term survival. The window contains 48 '
        'fully backed exposures spanning four hours, with 12 reference exposures in the '
        'shared-reference covariance I + 11^T/12.', '',
        '## Spectral calculation and data-quality limits', '',
        'Opacity is evaluated with Voigt profiles, spherical hydrostatic columns and Beer-Lambert '
        'saturation, using the validated projected annular geometry and fractional lunar blocking. '
        'Stellar PHOENIX intensity and ESO SkyCalc transmission multiply the planetary spectrum '
        'before LSF convolution and detector-bin integration. This improves on the earlier '
        'post-correction surrogate; differences from that pilot cannot be assigned to coverage alone. '
        'Bins with telluric transmission <0.3 or normalized stellar intensity <0.2 are excluded. '
        'Fixed stellar/telluric residual shapes and continuum terms are removed independently '
        'per detector interval and exposure. Their stochastic amplitudes are not redrawn in this screen.', '',
        'CO uses the existing ExoMol LTE input. H2O and CH4 use pinned public HITRANonline '
        'snapshots and ExoMol partition sums for temperature scaling. HITRAN contains observed, '
        'theoretical and semi-empirical parameters: the historical manifest label "measured-line" '
        'must not be read as meaning that every transition is experimentally measured. The '
        'current HITRAN citation page identifies HITRAN2024, but the API snapshot itself carries '
        'no edition tag; exact file hashes are retained instead. Both catalogs have zero missing '
        'lower-state-energy flags (25640 water and 91695 methane records across the two ranges). '
        'This checks temperature-rescaling inputs, not hot-line completeness or line accuracy.', '',
        '**H2O/CH4 hot-line completeness is not validated at 560--720 K.** These are not HITEMP '
        'calculations. HITEMP requires registered access; no access controls were bypassed. '
        'Missing hot lines are not a guaranteed conservative lower bound on information because '
        'they can change saturation and degeneracies. A declared H2 pressure-width proxy of '
        '0.0603 cm^-1/bar with exponent 0.5 is used for H2O/CH4, rather than air broadening; '
        'the base pressure is only 1 mbar, but this does not certify those broadening coefficients.', '',
        '## Numerical controls', '',
        'The strongest baseline (CH4/K2148, K=4, zero offset) passes the dedicated audit. '
        'Halving fine spectral sampling from 0.25 to 0.125 km/s changes the full reference '
        'by 0.0123 noise units and the lunar signal by 0.00303; increasing pressure nodes '
        'from three to five changes them by 2.11e-6 and 1.89e-7. Halving atmospheric '
        'finite-difference steps changes the projected norms by less than 3.3e-5 relatively. '
        'The rank-36 geometric compression has lunar relative error 8.6e-11 and is checked '
        'against explicit velocity shifting in unit tests. These controls do not certify '
        'every OAT corner or a new angular/radial convergence study; the preceding validated '
        'spatial geometry is reused.', '',
        '## Gate for the next recovery experiment', '',
        '1. Validate warm-complete CH4 opacity and line positions in K2148; use H2O and CO '
        'as independently uncertain constituents of a mixed H/He model, not summed signal norms.',
        '2. Recheck the ranking with that mixture and a target-specific throughput, PSF, LSF, '
        'readout strategy and time-dependent stellar/planetary displacement relative to tellurics.',
        '3. Only then run one matched K2148 recovery/null experiment, with free phase and period '
        'and fresh false-alarm calibration under the same atmospheric and contamination models. '
        'Do not reuse the old CO-only null threshold.',
        '4. If the ranking disappears after spectroscopic validation, report a conditional '
        'non-detection/upper-limit result instead of enlarging Monte Carlo or tuning coverage '
        'until a favorable noise realization appears.', '',
        '## Reproducibility and figures', '',
        'Canonical results are the six `species_screen_*_grid.csv` tables (43 rows total). '
        'The companion budget JSONs concern K=3 feasibility; the CSV rows carry the adopted '
        'K=4 budgets. `species_screen_inputs.json` pins the input requests and file hashes, '
        '`species_screen_numerical_audit.json` records the controls, and '
        '`species_screen_run_manifest.json` pins code, geometry and results. '
        'Raw third-party inputs are preserved locally in ignored `data/screening/raw/`, not '
        'silently re-licensed under the software license. The fetch script verifies this '
        'snapshot; a changed upstream response fails rather than replacing the experiment. '
        'A fresh checkout still needs these inputs and the preceding CO/geometry libraries.', '',
        '![Actual separate detector coverages](../outputs/species_screen_coverage.png)', '',
        '![Surviving local information](../outputs/species_screen_information.png)', '',
        '![One-factor sensitivity after atmospheric and depth projection](../outputs/species_screen_sensitivity.png)', '',
        '## Primary sources', '',
        '- [ESO CRIRES documentation index](https://www.eso.org/sci/facilities/paranal/instruments/crires/doc.html).',
        '- [ESO P116.1 manual, Table 20](https://www.eso.org/sci/facilities/paranal/instruments/crires/doc/CRIRES_User_Manual_P116.1.pdf).',
        '- [HITRAN parameter and missing-energy FAQ](https://hitran.org/faq/).',
        '- [HITRAN citation policy and HITRAN2024 reference](https://hitran.org/citepolicy/).',
        '- [HITEMP access and high-temperature lists](https://hitran.org/hitemp/).',
        '- [ExoMol water POKAZATEL](https://www.exomol.com/data/molecules/H2O/1H2-16O/POKAZATEL/).',
        '- [ExoMol methane MM](https://www.exomol.com/data/molecules/CH4/12C-1H4/MM/).', '']
    (root/'docs/species_screen_report.md').write_text('\n'.join(lines))
    files = [root/'scripts/species_screen_core.py', root/'scripts/screen_species_information.py',
             root/'scripts/audit_species_screen.py', root/'scripts/report_species_screen.py',
             root/'scripts/fetch_species_screen.py', root/'scripts/export_crires_coverage.py',
             root/'data/screening/crires_coverage.json', root/'docs/species_screen_inputs.json',
             root/'data/observing/multiband/phoenix.csv',
             root/'data/exomol/CO_Li2015/manifest.json',
             root/'outputs/multiband_cache/validation/geometry.npz']
    files += sorted((root/'src/xds').glob('*.py'))
    co_manifest = json.loads((root/'data/exomol/CO_Li2015/manifest.json').read_text())
    for metadata in co_manifest['files']:
        path = root/'data/exomol/CO_Li2015'/metadata['name']
        if hashlib.sha256(path.read_bytes()).hexdigest() != metadata['sha256']:
            raise RuntimeError(f'CO input differs: {path.name}')
        files.append(path)
    files += sorted((root/'docs').glob('species_screen_*_grid*'))
    files += [root/'docs/species_screen_numerical_audit.json']
    manifest = dict(local_diagnostics=43, new_recovery_trials=0, new_false_alarm_trials=0,
        numerical_gate_passed=True, hot_line_completeness_passed=False,
        next_candidate='K2148 CH4: spectroscopic validation first, no new Monte Carlo yet',
        files={str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (root/'docs/species_screen_run_manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print('Verified 43 local diagnostics; report and three PNG/PDF figures written; NO MONTE CARLO.')


if __name__ == '__main__':
    main()
