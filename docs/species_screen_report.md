# Molecular coverage screen: decision before further Monte Carlo

## Scope and decision

We evaluated 43 deterministic local diagnostics, not new recovery or false-alarm trials. The baseline uses the same synthetic low-gravity, large-companion system as the preceding pilot. K2148 with CH4 is the first candidate for spectroscopic validation; H2O is a useful alternative. The CO head near 1.565 microns does not justify a new recovery campaign in this configuration. **No new Monte Carlo is authorized by this screen alone.**

## What is being measured

Let s be the moon-induced spectrum, P the per-exposure spectral-nuisance projection, and W the count/reference-noise whitening operator. The protected norm is ||WP s||. The atmospheric norm additionally projects away the local Jacobian of temperature, log abundance, signed wind and microturbulent width on each of two limbs, with five coherent temporal controls (40 active columns). The final norm also removes a free coefficient of the mean planetary line profile in every exposure, before fitting the remaining atmospheric Jacobian. This distinguishes velocity/shape information from a scalar change in line depth. It does not establish unique lunar attribution.

These dimensionless norms are conditional on the known orbit, phase, planetary frame and centre track. They are neither calibrated detection significances nor empirical false-alarm probabilities. Atmospheric derivatives define an unbounded local tangent space, not a bounded nonlinear retrieval. No molecular line-position uncertainty, vertical gradients, clouds, continuum absorption or chemical-equilibrium prior is fitted.

## Results at K = 4

| Setting | Species | Protected norm | + Atmosphere | + Free depth | Depth-orthogonal OAT range |
|---|---|---:|---:|---:|---:|
| H1567 | CO | 0.149 | 0.056 | 0.046 | 0.015--0.123 |
| H1567 | H2O | 3.860 | 1.599 | 1.236 | 0.735--1.952 |
| H1567 | CH4 | 2.575 | 1.079 | 0.737 | 0.381--1.284 |
| K2148 | CO | 2.288 | 0.907 | 0.732 | 0.513--0.983 |
| K2148 | H2O | 3.694 | 1.546 | 1.213 | 0.762--1.806 |
| K2148 | CH4 | 5.024 | 2.294 | 1.666 | 1.036--2.331 |

The ranges span seven one-factor-at-a-time cases, not percentiles or joint uncertainty bounds: the 640 K baseline; abundance divided/multiplied by three; 560 and 720 K; and common stellar/planetary log-wavenumber shifts of -30 and +30 km/s relative to fixed tellurics. Baseline abundances are CO=1e-4, H2O=5e-4 and CH4=1e-4. Positive offset here increases log wavenumber; it is not the usual positive-receding radial-velocity convention. Offsets are fixed during the four-hour window, not a time-dependent BERV curve.

CH4/K2148 retains 1.666/5.024 = 33% of the protected norm after both projections (11% of its squared norm). Thus stronger opacity is not all independent kinematic information. Its 1.036--2.331 depth-orthogonal range exceeds CO/K2148 in corresponding OAT cases, but does not establish recoverability. H2O is comparable between H and K; CH4 is stronger in K than H for every corresponding case tested.

For CO alone, restricting H1567 to 1.55--1.58 microns gives a baseline depth-orthogonal norm of 0.0432, compared with 0.0456 over the full H setting. Inclusion of the head therefore captures most of the weak H-band CO information, without making it competitive with the K-band alternatives. This is a fixed-window comparison, not an optimized subset.

Each species is simulated separately as a trace constituent of H/He. These are alternative atmospheres sharing the same photons, not independent replicas whose norms can be added. A mixed-opacity model with independently uncertain abundances is required before combining species.

## Instrumental feasibility and adopted system

H1567 contains 21 non-vignetted detector intervals spanning 1.468933--1.779939 microns; K2148 contains 18 spanning 1.972256--2.452223 microns. Chip and order gaps are retained. These are two alternative CRIRES+ settings, not simultaneous H/K/M arms. The CO head is inside detector 2 of order 36 in H1567 (1.561942--1.572073 microns). Coverage was exported from ESO-254264 P116.1 Table 20; the ESO index states that this manual also applies to P117/P118. R=80000 and a Gaussian LSF are working assumptions, not a measured LSF or an approved exposure-time-calculator prediction.

The count model retains 49 m2 collecting area, 8% total efficiency, ten pixels per resolution bin, 12 e read noise and a 12900 e/pixel linearity ceiling. A 300 s cadence includes 2 s/read and 30 s/nod. At K=4 both settings select DIT=3 s, 54 reads and 162 s live integration per cadence (54% duty cycle). Median retained-bin errors are 629 ppm in H and 773 ppm in K. At K=3 H fails this particular extraction/peak-pixel model even at DIT=1.427 s (13232 e/pixel); K passes (9726 e/pixel, 111 s live). This is not a universal brightness limit: PSF, slit and extraction assumptions require target-specific verification. K=4 is used for a common valid comparison, not a brighter optimized comparison selected after seeing the molecular result.

The host is a synthetic 5700 K solar-radius star. The planet has Mp=0.25 MJ, Rp=1.4 RJ, T=640 K and v_eq=6 km/s on a 30-day orbit. The companion has Rm=4 RE, density 1 g/cm3 and a=3 Rp, giving a relative period of about 47.7 h and a mass ratio near 0.15. This massive-companion example is not a Kepler-1625 forecast. Its reflex motion, own stellar transit and atmosphere are not inferred jointly here. Instantaneous Roche/Hill checks do not establish long-term survival. The window contains 48 fully backed exposures spanning four hours, with 12 reference exposures in the shared-reference covariance I + 11^T/12.

## Spectral calculation and data-quality limits

Opacity is evaluated with Voigt profiles, spherical hydrostatic columns and Beer-Lambert saturation, using the validated projected annular geometry and fractional lunar blocking. Stellar PHOENIX intensity and ESO SkyCalc transmission multiply the planetary spectrum before LSF convolution and detector-bin integration. This improves on the earlier post-correction surrogate; differences from that pilot cannot be assigned to coverage alone. Bins with telluric transmission <0.3 or normalized stellar intensity <0.2 are excluded. Fixed stellar/telluric residual shapes and continuum terms are removed independently per detector interval and exposure. Their stochastic amplitudes are not redrawn in this screen.

CO uses the existing ExoMol LTE input. H2O and CH4 use pinned public HITRANonline snapshots and ExoMol partition sums for temperature scaling. HITRAN contains observed, theoretical and semi-empirical parameters: the historical manifest label "measured-line" must not be read as meaning that every transition is experimentally measured. The current HITRAN citation page identifies HITRAN2024, but the API snapshot itself carries no edition tag; exact file hashes are retained instead. Both catalogs have zero missing lower-state-energy flags (25640 water and 91695 methane records across the two ranges). This checks temperature-rescaling inputs, not hot-line completeness or line accuracy.

**H2O/CH4 hot-line completeness is not validated at 560--720 K.** These are not HITEMP calculations. HITEMP requires registered access; no access controls were bypassed. Missing hot lines are not a guaranteed conservative lower bound on information because they can change saturation and degeneracies. A declared H2 pressure-width proxy of 0.0603 cm^-1/bar with exponent 0.5 is used for H2O/CH4, rather than air broadening; the base pressure is only 1 mbar, but this does not certify those broadening coefficients.

## Numerical controls

The strongest baseline (CH4/K2148, K=4, zero offset) passes the dedicated audit. Halving fine spectral sampling from 0.25 to 0.125 km/s changes the full reference by 0.0123 noise units and the lunar signal by 0.00303; increasing pressure nodes from three to five changes them by 2.11e-6 and 1.89e-7. Halving atmospheric finite-difference steps changes the projected norms by less than 3.3e-5 relatively. The rank-36 geometric compression has lunar relative error 8.6e-11 and is checked against explicit velocity shifting in unit tests. These controls do not certify every OAT corner or a new angular/radial convergence study; the preceding validated spatial geometry is reused.

## Gate for the next recovery experiment

1. Validate warm-complete CH4 opacity and line positions in K2148; use H2O and CO as independently uncertain constituents of a mixed H/He model, not summed signal norms.
2. Recheck the ranking with that mixture and a target-specific throughput, PSF, LSF, readout strategy and time-dependent stellar/planetary displacement relative to tellurics.
3. Only then run one matched K2148 recovery/null experiment, with free phase and period and fresh false-alarm calibration under the same atmospheric and contamination models. Do not reuse the old CO-only null threshold.
4. If the ranking disappears after spectroscopic validation, report a conditional non-detection/upper-limit result instead of enlarging Monte Carlo or tuning coverage until a favorable noise realization appears.

## Reproducibility and figures

Canonical results are the six `species_screen_*_grid.csv` tables (43 rows total). The companion budget JSONs concern K=3 feasibility; the CSV rows carry the adopted K=4 budgets. `species_screen_inputs.json` pins the input requests and file hashes, `species_screen_numerical_audit.json` records the controls, and `species_screen_run_manifest.json` pins code, geometry and results. Raw third-party inputs are preserved locally in ignored `data/screening/raw/`, not silently re-licensed under the software license. The fetch script verifies this snapshot; a changed upstream response fails rather than replacing the experiment. A fresh checkout still needs these inputs and the preceding CO/geometry libraries.

![Actual separate detector coverages](../outputs/species_screen_coverage.png)

![Surviving local information](../outputs/species_screen_information.png)

![One-factor sensitivity after atmospheric and depth projection](../outputs/species_screen_sensitivity.png)

## Primary sources

- [ESO CRIRES documentation index](https://www.eso.org/sci/facilities/paranal/instruments/crires/doc.html).
- [ESO P116.1 manual, Table 20](https://www.eso.org/sci/facilities/paranal/instruments/crires/doc/CRIRES_User_Manual_P116.1.pdf).
- [HITRAN parameter and missing-energy FAQ](https://hitran.org/faq/).
- [HITRAN citation policy and HITRAN2024 reference](https://hitran.org/citepolicy/).
- [HITEMP access and high-temperature lists](https://hitran.org/hitemp/).
- [ExoMol water POKAZATEL](https://www.exomol.com/data/molecules/H2O/1H2-16O/POKAZATEL/).
- [ExoMol methane MM](https://www.exomol.com/data/molecules/CH4/12C-1H4/MM/).
