# Exomoon Velocity Shadow Toolkit

Research-code implementation of the **Exomoon Velocity Shadow** (XVS), a
Doppler-resolved distortion in planetary transmission spectra produced when an
orbiting satellite removes absorption from selected projected-velocity regions
of a rotating atmospheric terminator.

The package name is currently `xds` for historical compatibility with the
early Exomoon Doppler Shadow notation used during development.

## What The Model Does

The forward model builds time--velocity absorption maps for a thin effective
planetary terminator. It includes:

- a rigidly rotating planetary terminator;
- local Gaussian absorption profiles;
- a Keplerian satellite orbit in the planet-centred frame;
- an illumination blocking function, where the moon blocks stellar rays before
  they reach the atmospheric terminator;
- an observer-line blocking function, where the moon occults transmitted light
  on its way to the observer;
- differential maps relative to the moonless planet;
- simple diagnostics, cadence estimates, and approximate detectability tools.

The dimensionless maps use a local line contrast through
`PlanetConfig.line_depth`. Physical amplitudes in stellar-flux units are applied
separately by the detectability module through an effective atmospheric annulus
depth.

## Installation

From the repository root:

```bash
python -m pip install -e .
```

For development and notebooks:

```bash
python -m pip install -e ".[dev,notebooks]"
```

## Quick Start

Generate a Fig. 2-style time--velocity map:

```bash
python scripts/reproduce_fig2.py --preset paper-showcase
```

Generate the appendix geometry figure:

```bash
python scripts/appendix_terminator_geometry.py
```

Run the refined detectability search used for the manuscript figures:

```bash
python scripts/two_stage_lhs_search.py
python scripts/paper_snr_scatter_maps.py
```

Outputs are written to `outputs/`.

## Minimal Python Example

```python
from xds import MoonConfig, PlanetConfig, SimulationConfig, run_xds_model
from xds.diagnostics import map_diagnostics

planet = PlanetConfig(v_eq=12.0, line_sigma=1.5, line_depth=1.0)
moon = MoonConfig(radius=0.12, semi_major_axis=3.0, period=21.24, phase=0.08)
sim = SimulationConfig(transit_duration=16.0)

result = run_xds_model(planet, moon, sim)
diagnostics = map_diagnostics(result.time, result.velocity, result.delta_absorption)
print(result.delta_absorption.shape)
print(diagnostics.centroid[:5])
```

## Reproducing Manuscript Assets

The main reproducibility entry points are:

- `scripts/reproduce_fig2.py`: XVS time--velocity showcase.
- `scripts/appendix_terminator_geometry.py`: discretised terminator and blocking
  geometry.
- `scripts/two_stage_lhs_search.py`: heuristic pre-selection and forward-model
  refinement.
- `scripts/paper_snr_scatter_maps.py`: detectability scatter maps.
- `notebooks/02_interactive_xds_fig2.ipynb`: interactive Fig. 2 exploration.
- `notebooks/03_interactive_exovel_sweet_spot_scatter.ipynb`: interactive
  detectability figure.

Large generated `.npz`, `.png`, and `.pdf` files in `outputs/` are intentionally
not required for installation. Regenerate them from the scripts above.

## Scientific Scope

### Molecular Injection Pilot

A separate CO line-by-line pilot uses traceable ExoMol data, radial atmospheric
opacity, instrumental resolution and exposure integration. It compares a
known-trajectory lunar signal with independent line-depth changes per exposure:

```bash
python -m pip install -e '.[molecular]'
python scripts/fetch_co_template_data.py
PYTHONPATH=src python scripts/molecular_injection_recovery.py
PYTHONPATH=src python scripts/audit_co_template.py
```

See [the experiment report](docs/co_template_injection_recovery.md) for assumptions,
convergence and injection controls. The native pilot signal is not detectable
under the adopted noise assumptions; amplified recovery controls are numerical
tests, not physical detection predictions. ExoMol data have a separate license.

The follow-up [atmospheric-degeneracy experiment](docs/co_atmospheric_degeneracy.md)
compares uniform and two-limb temperature, CO abundance and wind changes:

```bash
PYTHONPATH=src python scripts/atmospheric_nuisance_recovery.py
PYTHONPATH=src python scripts/audit_atmospheric_nuisance.py
```

It tests known-orbit recovery after atmospheric fitting, not a blind search or
a proof of uniqueness against arbitrary atmospheric structure.

The [bounded nonlinear follow-up](docs/co_nonlinear_coherent_recovery.md) fits
the actual CO family with smooth, bounded atmospheric histories and a coupled
transparent-to-opaque lunar mask:

```bash
PYTHONPATH=src python scripts/nonlinear_co_recovery.py --n-mc 16
```

Its reduced-noise control keeps the physical moon unamplified. Reported
`sqrt(delta chi2)` values are model separations, not calibrated discovery
significances. Cached spectral grids can be regenerated and are not tracked.

The next [phase/period-blind pilot](docs/co_blind_search_report.md) calibrates
a finite score search against independent atmospheric nulls. Its scope and
predeclared choices are in the [direction review and protocol](docs/research_direction_blind_protocol.md).

```bash
PYTHONPATH=src python scripts/build_blind_co_library.py
PYTHONPATH=src python scripts/validate_blind_co.py
PYTHONPATH=src python scripts/blind_co_recovery.py --tag pilot
PYTHONPATH=src python scripts/audit_blind_grid.py
PYTHONPATH=src python scripts/summarize_blind_comparisons.py --tag pilot
PYTHONPATH=src python scripts/plot_blind_co.py --tag pilot
```

The [observing-contamination protocol](docs/observing_contamination_protocol.md)
adds PHOENIX stellar lines, ESO SkyCalc transmission/emission, count-based
detector noise and an exactly propagated finite shared reference. Stellar/terrestrial
post-correction amplitudes are explicit sensitivity assumptions, not measured
pipeline performance. The 39 m scenario is not an instrument forecast.

```bash
PYTHONPATH=src python scripts/audit_observing_metric.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/observing_contamination_pilot.py --tag pilot --workers 3
PYTHONPATH=src python scripts/audit_contaminated_null_starts.py --tag pilot
PYTHONPATH=src python scripts/summarize_observing_results.py --tag pilot
PYTHONPATH=src python scripts/plot_observing_contamination.py --tag pilot
```

The cropped input spectra and source hashes are in `data/observing/`; their
attribution and regeneration are described there. This pilot keeps the same
physical moon and full period/phase search. It does not rerun the population
search or calibrate a nonlinear global likelihood ratio. Checkpoints resume
only the same source/configuration and worker partition. Independent nulls
are required even after nuisance templates are removed, and all orbital
phases are retained in the randomized-phase injections.

The nonlinear CO emulator from the preceding step is required. The blind pilot
performs 1408 searches on 704 simulated data sets and can take tens of minutes.
An identical command resumes completed trials; changed code/configuration
requires a new tag. Empirical probabilities apply to the calibrated score,
not to the subsequent nonlinear candidate-fit likelihood ratio.

### Favorable-System Pilot

The [predeclared synthetic-system protocol](docs/favorable_pilot_protocol.md)
compares bright hosts, lower gravity and larger opaque companions. Its
[working report](docs/favorable_pilot_report.md) includes numerical validation,
instrumental counts, independently calibrated false alarms and recovery figures.
The opacity and masks are recalculated, not obtained by scaling the old signal.
The preceding CO spectral basis and ExoMol inputs are required.

```bash
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/build_favorable_libraries.py --group reference
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/build_favorable_libraries.py --group lowg
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/compress_favorable_libraries.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/validate_favorable_libraries.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/audit_favorable_interpolation.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/audit_favorable_score.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/favorable_recovery.py --tag pilot
PYTHONPATH=src python scripts/summarize_favorable_pilot.py --tag pilot
PYTHONPATH=src python scripts/plot_favorable_pilot.py --tag pilot
```

The recovery command launches six independent system/brightness jobs and can
take tens of minutes. Identical settings resume checkpointed trials. Changed
source, validation or libraries require a new tag; do not rebuild libraries
during an active run. All random-phase injections remain in the denominators.
Local-support atmospheric splines and vectorized score accumulation are checked
against the original numerical algorithms before calibration.

These are **conditional planetary-frame tests**, not forecasts for Kepler-1625
b-i or a complete massive-companion model. The large companion's mass enters
the relative period, but unknown reflex/centre motion, its own stellar transit
and atmosphere require a joint model before target-specific claims. The
instantaneous Roche/Hill screens do not establish long-term tidal survival.

### CO Multi-Band Coverage

The [multi-band protocol](docs/multiband_protocol.md) extends the same
low-gravity/large-companion system at K=3 to the CO fundamental (M),
first overtone (K) and second overtone (H). These are three CO bands,
not three molecular species. The [working report](docs/multiband_pilot_report.md)
separates local information, calibrated candidate flags and an orbital
estimator diagnostic. The original favorable-pilot results are preserved.

```bash
PYTHONPATH=src python scripts/fetch_multiband_inputs.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/build_multiband_libraries.py --band M
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/build_multiband_libraries.py --band H
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/validate_multiband.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/audit_multiband.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/multiband_recovery.py --tag pilot
PYTHONPATH=src python scripts/report_multiband.py --tag pilot
```

The preceding favorable libraries and raw geometry must exist first. The fetch
step restores the exact versioned compressed input crops by default.
Downloading anew with `--download` requires requests, astropy and skycalc_cli
(or its wheel via `--client-wheel`); changed inputs fail the pinned checks.
Public input URLs and hashes are retained in `docs/multiband_inputs.json` and
the compressed archive is verified using `docs/multiband_archive.json`.
The three coverage workers perform 1368 blind searches and can take tens of
minutes. Checkpoints resume only with identical source/inputs/settings.

Combined coverage is conditional on **independent simultaneous detector arms**,
not an available CRIRES+ mode. It does not grant a single-arm instrument three
full transit observations at no time cost. Total source+background charge is
screened for linearity in each arm. Photon noise is independent between disjoint
bins, but the atmospheric/stellar/telluric histories are shared across bands.
Every coverage has its own independent null calibration; old K thresholds and
square-root line-count gains are not transferred to the combined conditions.

### Molecular Information Before More Monte Carlo

The [local-screen report](docs/species_screen_report.md) compares CO, H2O and
CH4 separately in actual CRIRES+ H1567 and K2148 detector intervals. It includes
local atmospheric uncertainty, an independent line-depth control, readout
feasibility and numerical checks. These 43 deterministic diagnostics launch
**no recovery or false-alarm simulations**. The preceding pilot is preserved.

```bash
PYTHONPATH=src python scripts/fetch_species_screen.py --client-wheel /path/to/skycalc_cli.whl
for setting in H1567 K2148; do
  for species in CO H2O CH4; do
    OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/screen_species_information.py --setting "$setting" --species "$species"
  done
done
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/audit_species_screen.py
PYTHONPATH=src python scripts/report_species_screen.py
```

The report reads these six canonical per-setting/per-species CSVs. Running the
screen without filters instead writes one combined CSV. SkyCalc, requests and
astropy are needed only for input fetching;
the numerical screen uses the existing SciPy/NumPy dependencies. The prior
CO inputs, PHOENIX crop and validated direct geometry are prerequisites.

H2O/CH4 use hash-pinned public HITRAN snapshots, **not validated hot-complete
lists**. Raw third-party data remain local in ignored `data/screening/raw/`.
The preferred next candidate is K2148/CH4, conditional on spectroscopic and
mixed-opacity validation; the screen does not authorize a larger Monte Carlo
or provide a new detection significance.

### Public CH4 Hot-Opacity Cross-Check

The [CH4 validation report](docs/ch4_opacity_validation_report.md) compares the
standard-catalog screen with the public petitRADTRANS Hargreaves/HITEMP opacity
table at R=1e6. A checked partial download extracts about 31 MB from the 5.8 GB
file, retaining only K2148 and the relevant temperature/pressure nodes. No raw
registered HITEMP files or credentials are needed. The original screen remains
unchanged; the new adapter supplies opacity arrays to its same forward operator.

```bash
# h5py and requests are needed only for the public HDF5 extraction.
PYTHONPATH=src python scripts/fetch_ch4_opacity_reference.py --extract
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/validate_ch4_opacity.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/audit_ch4_opacity_forward.py
PYTHONPATH=src python scripts/report_ch4_opacity_validation.py
```

The preceding species-screen inputs and direct geometry are prerequisites.
Native-temperature comparisons avoid interpolation of the nominal opacity;
640 K interpolation and atmospheric derivatives have separate sensitivity
controls. Numerical convergence does not certify absolute spectroscopic
completeness or line-position accuracy. No new recovery/null trials are launched.
The raw crop remains in ignored `data/screening/raw/` with its source terms,
content ETag, range checksums and crop hash recorded separately.

### Mixed Atmosphere at 666 K

The [mixed-species report](docs/mixed_species_report.md) compares CH4 alone with
CH4/H2O/CO in K2148, summing abundance-weighted opacity **before saturation**.
Independent molecular abundances are fitted in a local tangent diagnostic,
with shared limb temperature/wind/width; a nested control also permits
molecule-dependent winds and widths. The photons, geometry and instrument
budget are unchanged. No Monte Carlo or false-alarm trials are added.

```bash
# Public HDF5 extraction requires h5py and requests, as in the CH4 reference step.
PYTHONPATH=src python scripts/fetch_mixed_opacity_inputs.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/diagnose_mixed_species.py --mode linear
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/diagnose_mixed_species.py --mode log_inverse_T
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/audit_mixed_species.py
PYTHONPATH=src python scripts/report_mixed_species.py
```

The preceding species-screen and CH4 reference data/geometry are prerequisites.
H2O uses a separately pinned public pRT POKAZATEL high-resolution crop. At
666 K CH4 is at a native opacity node, but H2O requires 600--700 K interpolation;
thermal derivatives also remain subject to source-grid uncertainty. Independent
abundances are not a chemical-equilibrium or population prediction. Results are
conditional local norms, not calibrated detection significances. The original
single-species results and production integration operator are preserved.

### Small Mixed-Atmosphere Recovery Pilot

The [pilot report](docs/mixed_recovery_report.md) and
[frozen protocol](docs/mixed_recovery_protocol.md) extend the mixed-opacity
diagnostic to free lunar period and phase. A shared local atmospheric null
includes independent molecular responses and both opacity-interpolation
endpoints. Nonlinear patch mixtures supply the background and injected shadow;
an intermediate opacity prescription is held out for validation. This is a
conditional score experiment, not a joint bounded nonlinear retrieval.

```bash
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/build_mixed_recovery.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/audit_mixed_recovery.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/mixed_recovery_pilot.py --tag pilot
OPENBLAS_NUM_THREADS=1 PYTHONPATH=src python scripts/report_mixed_recovery.py --tag pilot
```

The preceding mixed-species inputs and favorable-system moving geometry are
prerequisites. The library, search banks and checkpointed trial records are
ignored numerical outputs; their hashes and the versioned decision/calibration
tables accompany the report. Resume requires identical source and inputs.
Library construction and both full orbital banks require substantial memory
and disk space; reporting reuses those banks without adding random draws.

The 288 realizations comprise 156 calibration nulls, 72 independent validation
nulls and 60 injections. The minimum empirical p-value is 0.025. There are no
validation flags, five injection candidate flags, and no flagged candidates
meeting the predefined orbital-agreement diagnostic. These small denominators
do not establish precise false-alarm or recovery rates. Earlier experiments
and the production operator remain unchanged.

### Limitations

This is a minimal forward model intended for reproducibility and exploratory
extensions. It is not yet a full retrieval or population-inference framework.
Current assumptions include a thin effective terminator, solid-body rotation,
Gaussian local line profiles, parallel stellar rays, geometric blocking masks,
and approximate detectability scaling.

## Development

Run the test suite with:

```bash
python -m pytest
```

## Citation

If you use this code, please cite the accompanying manuscript and the software
record described in `CITATION.cff`.
