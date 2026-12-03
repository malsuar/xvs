# Mixed CH4/H2O/CO atmosphere at 666 K in K2148

## Main result

The correct opacity mixture retains a final local norm of 2.012, compared with 1.579 for CH4 alone: a 27.4% increase in norm at the same photon budget. The value remains 2.002 when molecule-dependent wind and width contrasts are also allowed. This is a controlled local-information result, not a new detection significance, recovery fraction or false-alarm probability. No Monte Carlo trials or orbital/phase searches were added.

## Physical mixture and fixed assumptions

The abundance-weighted cross section and local absorption entering the transmission calculation are

$$\kappa_{\rm mix}(v,P,T)=\sum_s X_s\,\sigma_s(v-u_s,P,T,\xi_s),\qquad a_{\rm loc}=1-\exp[-N_{\rm gas}\kappa_{\rm mix}].$$

The sum is performed before Beer-Lambert saturation and before radial integration, rotational shifts, stellar/telluric weighting, instrumental convolution and detector binning. All species share the same atmospheric elements and blocking geometry. Baseline mole fractions are CH4=1e-4, H2O=5e-4 and CO=1e-4. The H/He mean molecular weight remains 2.3 under a trace-species approximation; abundances are not drawn from chemical equilibrium. A nonzero species-relative wind shifts its opacity before summation and saturation. The common bulk wind is applied by the unchanged translation of the total absorption profile.

The synthetic system is the previous low-gravity, large-companion pilot: Mp=0.25 MJ, Rp=1.4 RJ, equatorial rotation 6 km/s, companion radius 4 RE at 3 Rp, solar-radius host. It is not a Kepler-1625 forecast or the unique paper showcase. Spectroscopic and hydrostatic temperature is 666 K; the already validated geometric integration domain and contact phase are retained from the preceding pilot. Known planetary frame/centre motion is assumed. Companion atmosphere, its separate stellar transit and unknown reflex motion are not jointly fitted.

Retain the same 18 actual K2148 detector intervals/gaps, R=80000 Gaussian LSF, K=4 brightness, 48 five-minute cadences, 162 s live integration per cadence and 12 reference exposures. The same 9189 bins survive stellar/telluric masking. The count/reference-noise model, fixed spectral-nuisance projection and photons are shared, not replicated per molecule.

## Sources and temperature caveat

CH4 uses the frozen public pRT Hargreaves/HITEMP R=1e6 opacity crop; CO uses the preceding ExoMol Li2015 LTE calculation. H2O now uses the public pRT POKAZATEL R=1e6 product, not the preceding standard-catalog water approximation. Only about 32 MB were extracted from the 4.68 GB water file by validated HTTP ranges. The crop retains 500/600/700/800 K and 1e-5/1e-4/1e-3 bar. URLs, supplied DOI/schema, source-content ETag and exact range/crop checksums are recorded in `mixed_species_water_reference.json`. No registered files or credentials were accessed. Source terms are retained separately from the software license.

**666 K is native for the nominal CH4 opacity, but not for H2O.** Water is interpolated between 600 and700 K; CH4 temperature derivatives also require off-node values. We compare linear opacity/T with log opacity/inverse-T interpolation for both tabulated molecules. Below each table minimum pressure the corresponding lowest-pressure spectrum is used; wavelength and temperature extrapolation are forbidden. Water and methane supplied thermal masses are 18 and16 amu, respectively; CO uses its prior molecular mass/broadening prescription. No new absolute completeness or independent experimental line-position validation is claimed.

## Independent atmospheric controls

Every parameter has separate responses on the two limbs with five coherent temporal controls. A single hydrostatic atmosphere has a common temperature per limb, rather than arbitrarily assigning independent kinetic temperatures to three co-spatial molecules. The primary model has three independent log abundances plus common temperature, wind and microturbulence: 60 columns, versus 40 for CH4 alone. A linked-composition control retains a common abundance scale at fixed ratios (40 columns). A conservative extension adds water/CO wind and width contrasts relative to methane (100 columns); these allow tracer-dependent kinematics without duplicating a redundant common wind column. The three mixture subspaces are nested.

Finite-difference steps are 5 K, 0.05 in log abundance and 0.05 km/s in wind/width. Abundance perturbations change opacity, not independently added line spectra. Signal and all atmospheric derivatives use the same mixed opacity model. Columns are normalized before SVD with the previous 1e-8 relative cutoff. These are unbounded local tangent projections, not bounded nonlinear posteriors. A free coefficient of the mean total planetary line profile is additionally removed in every exposure.

| Case | Active atmospheric rank | Protected norm | + Atmosphere | + Free depth |
|---|---:|---:|---:|---:|
| CH4 only | 40 | 4.415 | 2.244 | 1.579 |
| Mixture, linked composition | 40 | 5.661 | 2.837 | 2.056 |
| Mixture, independent abundances | 60 | 5.661 | 2.774 | 2.012 |
| Mixture, tracer contrasts | 100 | 5.661 | 2.766 | 2.002 |

Freeing molecular abundances reduces the final mixture norm by 2.16% relative to linked composition. Independent tracer wind/width contrasts remove a further 0.47%. The gain over CH4 survives these particular local controls, but the norms remain conditional on fixed geometry, phase and frame; a value near 2 is not a calibrated 2-sigma discovery or evidence for high orbital recovery.

## Why separate saturated spectra cannot be added

For two species, $A_{12}=A_1+A_2-A_1A_2$ before any geometric/instrumental averaging. The overlap term is lost if already saturated absorption spectra are summed. The explicitly incorrect sum of three isolated spectra gives a peak lunar deficit of 253.3 ppm, compared with 192.3 ppm for the correct opacity mixture. This is a negative control, not a competing physical model or an independent-photon S/N estimate. Peak values can occur at different wavelengths; they are not the maximum pointwise difference.

## Numerical and interpolation controls

The CH4-only limit reproduces the frozen hot-CH4 fields to better than 1e-12 absolute and its projected diagnostic to better than 1e-8 relatively. Pure/zero-opacity limits, species permutation, analytic overlap saturation, independent derivative construction, nested projections and delegation to the frozen integration operator are unit tested.

The full-mixture audit uses the preceding 0.1 noise-unit map and 2% derivative-step tolerances. Details are retained in `mixed_species_numerical_audit.json`.

- fine_spectral: reference change 0.0139 noise units; lunar change 0.00337.
- pressure_nodes: reference change 0.00064 noise units; lunar change 7.24e-05.
- Halving all derivative steps: maximum relative projected-norm change 4.68e-05.

Switching both tabulated molecules to the alternative temperature interpolant changes the primary free-abundance mixture norm by 0.145%, and the tracer-contrast result by 0.096%. This is interpolant sensitivity, not an error bound on the unknown true spectrum.

- Water at 666 K, difference between interpolants: 0.727--4.82% relative L1 across detectors.
- Water held-out 700 K, linear: 3.44--19.6% relative L1 across detectors.
- Water held-out 700 K, log/inverse T: 1.98--2.37% relative L1 across detectors.
- Water 1e-5 to1e-4 bar sensitivity: 0.0161--0.033% relative L1 across detectors.

The held-out water test reconstructs 700 K using the adjacent retained 600 and800 K nodes. It is a wider gap than the nominal 600--700 K interpolation near 666 K, not a direct bound on the latter. Numerical convergence cannot establish spectroscopic accuracy.

## Decision before Monte Carlo

The mixed atmosphere is the appropriate next signal/null model; the modest local gain survives independently uncertain abundances and the tracer-kinematics control in this fixed example. Do not sum old single-species S/N values or reuse the CO-only/CH4-only false-alarm thresholds. A subsequent recovery, if undertaken, should be a small matched mixed-opacity experiment with free period/phase and a fresh null calibration, carrying the temperature-interpolation and previously identified contamination uncertainties. These diagnostics do not justify a large population search or a target-specific detection forecast. No such recovery is included in this change.

## Figures

![Mixture information and independent uncertainty](../outputs/mixed_species_information.png)

![Saturation and physical spectral/temporal deficits](../outputs/mixed_species_saturation.png)

![Interpolation sensitivity and water source checks](../outputs/mixed_species_interpolation.png)

## Sources and reproducibility

- [Official pRT opacity sources and public access](https://petitradtrans.readthedocs.io/en/latest/content/available_opacities.html).
- [POKAZATEL water line list](https://doi.org/10.1093/mnras/sty1877).
- [CH4 hot-list reference](https://doi.org/10.3847/1538-4365/ab7a1a).
- [Preceding CH4 validation](ch4_opacity_validation_report.md).

The two `mixed_species_diagnostics_*.csv` files carry all eight local projections. Raw public opacity crops and map caches remain local/ignored; versioned manifests pin their content. `mixed_species_run_manifest.json` pins code, prior frozen reports, geometry and numerical outputs. No predecessor source or result was overwritten.
