# CO multi-band extension: controlled recovery and false alarms

## Scope

We extended the favorable low-gravity, large-companion case to three disjoint CO vibrational bands. This is NOT a multi-species atmospheric retrieval: water and methane are not included. The synthetic solar host has K=3; the planet has Mp=0.25 Mj, Rp=1.4 Rj, T=640 K, veq=6 km/s and CO abundance 1e-4. The opaque companion has radius 4 Earth radii, density 1 g/cm3 and a=3 Rp. Its period is 47.66 h including companion mass. The same four-hour central window, five-minute exposure averages and known planetary rest frame/centre track are retained. These are not parameters inferred for Kepler-1625 b-i.

The combined conditions assume independent simultaneous H/K/M arms, each with 8% efficiency over disjoint wavelengths and its own linear detector schedule. This is a CONDITIONAL instrument design benchmark, not an available CRIRES+ mode or a certified ETC calculation. No spectral bin or photon is repeated. An actual single-arm instrument would need time sharing or additional transits; this experiment does not forecast either.

The inherited collision/Roche/Hill/rotational-breakup screens are instantaneous checks. They do not establish formation, age-dependent radius/chemistry, atmospheric retention or long-term tidal survival for this inflated planet and massive companion. Host, radius, mass and spin uncertainties are not searched here.

## Bands and count budget

| Band | Wavelength [um] | Usable / total bins | DIT [s] | Live / 300 s [s] | Median bin noise [ppm] | Intrinsic / retained peak [ppm] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| K | 2.273--2.353 | 3455/3468 | 2 | 134.000 | 606.2 | 140.697 / 140.697 |
| M | 4.505--4.878 | 6290/7966 | 3 | 162.000 | 1357.8 | 328.012 / 319.607 |
| H | 1.600--1.667 | 4082/4082 | 1.427 | 111.306 | 529.7 | 2.479 / 2.479 |

The 12C16O fundamental (M), first overtone (K) and second overtone (H) are recalculated from ExoMol Li2015 transitions with temperature-dependent LTE strengths, H2 broadening, spherical hydrostatic columns, abundance saturation and local wind. PHOENIX and ESO SkyCalc are fetched over each padded interval; no K spectrum is extrapolated into H/M. The stellar continuum follows the inherited 5700 K Planck/Fnu slope normalized at Ks. This monochromatic normalization is not a full broadband photometric calibration.

These are predeclared illustrative windows, not an optimization over each full photometric band. In particular, the H interval is only 1.600--1.667 um and excludes the strongest 640 K CO lines near 1.56535 um. It contains 6.24% of the integrated CO line strengths over 5555--6667 cm-1. This is a line-list diagnostic, not a transmission or information fraction. The small H increment therefore applies only to the selected interval; it must not be generalized to all of H. Extending or optimizing that window requires new spectra, counts and null calibration.

R=100000 LSF and detector-bin integration are applied independently within each arm. Fixed masks retain telluric transmission >=0.3 and stellar normalized flux >=0.2. Six fixed spectral nuisance directions are removed per band; derivatives and shifts never cross spectral gaps. Detector linearity screens source+sky+thermal+dark charge, with a conservative peak/mean factor 2, before choosing a supported DIT. The budget includes sky subtraction, read/dark noise, a 280 K instrumental thermal surrogate, 2 s/read plus 30 s/nod overhead and one hour of shared out-of-transit reference. The exact I + 11^T/12 covariance is applied separately to each wavelength bin. These efficiencies, detector assumptions and residual amplitudes are not measured instrument/pipeline performance.

## Local information is not recovery

| Coverage | Retained bins | Before spectral protection | After spectral protection | Common atmosphere local norm | Independent per-band atmospheres | Ratio to K |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| K | 3455 | 3.7677 | 3.5973 | 1.4610 | 1.4610 | 1.0000 |
| KM | 9745 | 4.8444 | 4.5238 | 2.0098 | 1.9242 | 1.3757 |
| HKM | 13827 | 4.8445 | 4.5239 | 2.0105 | 1.9242 | 1.3762 |

These are noise-weighted physical model separations at the predeclared contact phase, not discovery significance. The same bounded temperature, CO abundance and signed wind histories are shared across bands and fitted with five temporal controls per limb/quantity (30 parameters). The extra band ratios follow the same physical CO opacity rather than free copies of a lunar line. The modest M gain and almost negligible H increment are outcomes of line strengths, saturation, telluric/stellar masks, count noise and atmospheric degeneracy, not an imposed square-root line-count multiplier.

The stored full_norm is already AFTER projection of the fixed stellar/telluric spectral nuisance directions. It is full only relative to the subsequent atmospheric tangent projection. The separate before-protection column makes this distinction explicit; no unprotected recovery probability or unprotected false-alarm calibration is inferred from that local norm.

The independent-atmosphere column is a local sensitivity check only: it projects each band against its own 30 atmospheric controls before adding squared norms. Its smaller value quantifies the leverage supplied by assuming a common isothermal atmosphere across different line-forming heights. It is not a separately calibrated recovery experiment. Vertical temperature/wind gradients are absent from the joint model, so the common-atmosphere gain should not be treated as guaranteed in a real atmosphere.

## Independent calibration and recovery

For each coverage we ran 64 calibration nulls per atmosphere/stellar/telluric/combined family, 32 independent validation nulls per family, and 24 injections per clean-fixed/combined-fixed/combined-uniform-phase group. These are paired underlying realizations across coverage, NOT independent repeated planetary transits. All random phases remain in denominators. Planetary atmospheric, stellar and telluric temporal histories are shared across bands; their systematic errors do not average down as independent weather. Photon noise is independent between disjoint wavelength bins.

Every data set is searched over 73 logarithmic periods x 1024 phases with three local refinements, physical P-a coupling and the same bounded efficient-score statistic. The orbit is not supplied to the search. Each coverage has its own calibration: p=(1+count[Tcal>=Tobs])/(1+Ncal), and the robust p is the maximum over the four null-family tails. Diagnostic alpha=0.05 and 64 calibration draws give minimum p=1/65, not zero. The test is calibrated for this finite search algorithm and represented nuisance distributions, not a globally optimized nonlinear likelihood ratio. No five-sigma claim or survey-wide/coverage-selection correction follows from these samples.

| Coverage | False flags: atmospheric | Stellar | Telluric | Combined |
| --- | ---: | ---: | ---: | ---: |
| K | 0/32 | 0/32 | 3/32 | 3/32 |
| KM | 0/32 | 0/32 | 0/32 | 2/32 |
| HKM | 1/32 | 0/32 | 0/32 | 2/32 |

| Coverage | Injection flags: no added stellar/telluric | Combined fixed phase | Combined uniform phase |
| --- | ---: | ---: | ---: |
| K | 1/24 | 3/24 | 1/24 |
| KM | 0/24 | 5/24 | 1/24 |
| HKM | 0/24 | 5/24 | 1/24 |

| Coverage | Flag + orbit match: clean fixed | Combined fixed | Combined uniform |
| --- | ---: | ---: | ---: |
| K | 0/24 | 0/24 | 0/24 |
| KM | 0/24 | 0/24 | 0/24 |
| HKM | 0/24 | 1/24 | 0/24 |

The separately predeclared orbit-match diagnostic requires a candidate flag, period error <=10% and circular phase error <=0.05 cycle. It is not a posterior confidence region or an extra selection of simulated systems. Candidate flags must not be reported as orbital recovery. Exact two-sided 95% binomial intervals are supplied in the rate table/figure; zero among 32 nulls still permits a false-candidate fraction up to 10.9%, and zero among 24 injections permits a candidate fraction up to 14.2%. Small differences in counts do not establish a statistically resolved gain in power. The new K Monte Carlo uses a new paired seed, so its realized counts need not equal the preceding favorable pilot.

In K, K+M and H+K+M order, combined-contamination fixed-phase injections yield 3/24, 5/24, 5/24 candidate flags, versus 3/32, 2/32, 2/32 in independent combined nulls. Uniform-phase injections yield 1/24, 1/24, 1/24; their denominators include phases with no atmospheric interception. The exact intervals are broad: the apparent fixed-phase gain is not by itself a robust demonstration of greater recovery power. The experiment without added stellar/telluric residuals yields 1/24, 0/24, 0/24, so the extra contaminated flags must not be interpreted as intrinsic molecular sensitivity alone.

The flagged fixed-phase orbit-match counts are 0/24, 0/24, 1/24; the uniform-phase counts are 0/24, 0/24, 0/24. An isolated estimator match cannot establish orbital characterization. In particular, the tiny H contribution does not justify interpreting a change of one match as a new orbital constraint.

Nonzero uniform-phase template support is {'K': 12, 'KM': 12, 'HKM': 12} (each denominator remains 24). This is only a geometric-support diagnostic, not an observational threshold or a selected recovery sample.

There are 1368 verified searches over 456 paired underlying realizations. Of 4104 local seeds, 116 did not report convergence; best computed/grid fallback values are retained identically in calibration and testing. The largest nonlinear-null start spread is 8.816e-06 in chi2 (0 cases above 1e-3). These diagnostics qualify the finite search algorithm and are not proof of a continuous global optimum.

## Numerical checks

The old K observing inputs match exactly. The new H/M physical spectra pass off-grid uncompressed comparisons and 0.125 versus 0.25 km/s spectral sampling checks; combined 144 radial x 720 angular x 32 exposure-node calculations are compared with 72 x 480 x 16. New wavelength-dependent radial opacity weights are explicitly tested. All reported map-error norms are below 0.1 actual-noise units. Per-band spectra are assembled into a joint physical library with fixed 1e-12 squared-tail compression. Actual-library tests verify native versus joint shadows and full 74752-template scores. Pretransforming the fixed observing operator through the tensor spline is algebraically equivalent, including analytic Jacobians; it is not an approximation to the likelihood or an extra signal gain.

## Interpretation and remaining limits

K+M increases the local kinematic norm by a factor 1.376; adding H changes it by 0.032%. Thus the same number of extra spectral bins does not imply the same gain in distinguishable lunar information. Interpret the injection counts together with the independent null controls, not the strongest selected maximum.

This remains a conditional CO-only atmospheric-component test. It omits other planetary absorbers, CIA/clouds, a chemical-equilibrium calculation, wavelength-dependent limb darkening/CLV beyond the inherited surrogate, and additional M-band planet/companion thermal spectra or eclipses. The non-negligible companion mass (Mm/Mp~0.146) produces planetary reflex motion and centre displacement; their uncertainties, the companion stellar transit/RM and its own atmosphere remain absent. They cannot be assumed harmless in a real target. Instrumental calibration errors and unknown shared-reference systematics outside the represented families are not calibrated here.

Atmospheric states are evaluated once per exposure, while moon motion and stellar weighting are quadrature-averaged over the five-minute interval. Individual detector-live intervals and continuous intra-exposure atmospheric variability are not separately integrated.

The inherited observing surrogate uses a fixed mid-window transmission/noise vector at zero systemic/barycentric velocity offset. Post-correction stellar/telluric residuals are added after instrumental binning; it is not a full high-resolution multiplication of star x telluric x planet followed by the LSF. Time-dependent telluric masking, barycentric/systemic velocity and a full raw-spectrum reduction can materially change M-band reach and need their own calibration. The modest M gain here must therefore not be interpreted as a universal limit on the fundamental CO band.

A further coverage experiment should include the stronger 1.56 um CO region before drawing a full-H conclusion. A scientifically distinct extension would include real H2O/CH4 opacity and independently constrained abundances, checking whether cross-species information breaks atmospheric degeneracy. Neither amounts to repeating a K template across more wavelengths, and no recovery gain is assumed in advance.

## Referee-response wording

We extended the controlled experiment from the 2.3 um CO overtone to disjoint H-, K- and M-band CO intervals. The spectra are recomputed from molecular transitions, rather than by scaling the original line count. The same atmospheric histories and orbital search are used jointly across bands; photon/sky/thermal/read noise, detector linearity and finite-reference covariance are retained per channel. Independent no-moon realizations recalibrate false alarms for every coverage. We report injection candidate fractions separately from period/phase estimator accuracy and local information. The combined cases are explicitly conditional on a simultaneous multi-arm design and should not be interpreted as an available CRIRES+ mode or a target-specific detection forecast.

For the predeclared favorable phase, adding M raises the local atmospheric-orthogonal norm from 1.46 to 2.01, while the selected 1.600--1.667 um H interval contributes negligibly for this CO-only atmosphere. This does not cover the stronger 1.56 um CO region or other molecular species. Under combined contamination, the fixed-phase candidate fractions are 3/24, 5/24, 5/24, with broad sampling intervals and no established robust orbital recovery. The corresponding uniform-phase fractions are 1/24, 1/24, 1/24. We therefore present these as controlled sensitivity tests, not evidence of a practical detection capability.

## Reproduction and assets

See multiband_protocol.md, README commands, numerical validation JSON, input provenance and the frozen configurations. Exact third-party PHOENIX/ESO input crops are preserved in data/observing/multiband_inputs.npz and verified by multiband_archive.json; the fetch command restores these without depending on future service responses. The preceding population selection and favorable-pilot source/results remain unchanged. ExoMol-derived spectra remain CC BY-SA 4.0 with Li et al. (2015) attribution, separately from the software license. Large derived physical libraries and graphics are regenerated rather than committed as raw inputs.

- spectra.png/pdf: physical bands, telluric transmission and retained-bin noise.
- maps.png/pdf: same orbit at an actual CO line in each band; independent color scales.
- information.png/pdf: full versus kinematic local norms and detector budget.
- numerics.png/pdf: direct-state and combined-refinement errors.
- recovery.png/pdf: held-out false candidates, injection flags and orbit diagnostic.
- null_tails.png/pdf: independent per-coverage calibration tails.
- orbits.png/pdf: maximum-score period/phase errors, not posterior regions.

Figure filenames use outputs/multiband_pilot_ as prefix.

Primary sources: [ExoMol CO Li2015](https://exomol.com/data/molecules/CO/12C-16O/Li2015/), [ESO SkyCalc](https://www.eso.org/observing/etc/doc/skycalc/helpskycalc.html), [CRIRES+ instrumental coverage](https://www.eso.org/sci/facilities/develop/instruments/crires_up.html).
