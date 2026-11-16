# Small mixed-atmosphere orbital recovery pilot

## Scope and main finding

This experiment contains 288 independent data realizations and 576 interpolation-specific orbital searches, with free period and phase. Among the 60 injected data sets, 5 pass the robust candidate rule and 0 additionally meet the predeclared orbit-agreement diagnostic. Independent null validation produces 0/72 flags. Small denominators and coarse empirical tails preclude a precise power/FAP estimate. Neither a candidate flag nor a maximum in the search map is by itself evidence that the injected moon orbit has been recovered.

## Preserved physical model

Retain the preceding synthetic 0.25 MJ,1.4 RJ planet, 4 RE opaque companion, 666 K mixed CH4/H2O/CO atmosphere and K2148/K=4 count budget. Opacities are summed before saturation. The geometry, masses, companion radius, projected rotation and planetary reference frame are treated as known; this is not a target forecast or a full binary/companion-atmosphere model. No new favorable system was selected.

The observation retains 48 five-minute cadences (162 s live each), actual detector gaps/masks, R=80000, fixed source stellar/telluric weighting and 12 shared reference exposures. Photon noise is drawn once in a fixed orthonormal physical-information subspace; the shared-reference covariance is whitened exactly. The star/telluric residual experiment is a sensitivity surrogate, not validated ETC or pipeline performance. In particular it does not replace a full time-dependent observer-frame BERV/throughput calculation.

## Search and atmospheric treatment

The period grid spans 30.575--86.063 h, set by the same instantaneous Roche/Hill and geometric screens, with 73 logarithmic periods and 1024 phases over the full cycle. Semimajor axis changes with period through Kepler's law, including the companion mass. Three separated peaks per interpolation endpoint are refined with the previous optimizer. Failed refinements retain their grid fallback and are not discarded. Instantaneous screens do not certify tidal survival.

The null is the local atmospheric tangent fit, not a global bounded nonlinear retrieval. It includes the 100-column molecular-abundance, temperature and tracer wind/width response from EACH endpoint recipe, plus a global reference-spectrum interpolation difference. Two depth shapes are free in every exposure. The joint null rank is 201, after the depth projection; the joint spectral rank is 994. The search uses the two nominal physical shadow spectra, optimizing amplitude in [0,1], period and phase after that shared null projection. It is an empirically calibrated conditional score, not a nonlinear likelihood-ratio theorem or simultaneous posterior on atmospheric/lunar parameters.

Nonlinear weather is present in the injected background AND lunar signal. Each limb is a coherent positive patch-area mixture of three exact radiative-transfer states: nominal 666 K, a 646 K cold anchor and a 686 K warm anchor. Their independent abundances, winds and widths are specified in the frozen protocol; time-varying softmax patch weights have five controls. This represents unresolved heterogeneity, not a single homogeneous atmosphere following an inferred temperature trajectory. Patch weights are constant within each five-minute exposure; the orbit itself is integrated at 16 quadrature points. The alternative templates are not updated to a joint nonlinear weather solution; that mismatch is explicitly tested by the pilot.

Interpolation endpoints eta=0/1 refer to linear opacity/T and log opacity/inverse-T recipes. The held-out eta=0.5 states average cross sections BEFORE saturation, not endpoint fluxes; their physical spectra do not train the fitted spectral/null basis. The statistic takes the maximum over both recovered endpoint recipes for EVERY calibration, validation and injection, so recipe selection is part of the look-elsewhere calibration. This envelope is not a probability distribution for the true molecular opacity.

## Fresh false-alarm calibration

There are four independent calibration groups of 39 draws: each interpolation endpoint with nonlinear weather alone or weather plus stellar/telluric residuals. The residual sensitivity ranges remain 3--15% retention of the stellar surrogate, 0.1--0.5% telluric optical-depth error, and 3--15 m/s wavelength drift, correlated on 0.7 h. The same temporal realization spans all detector intervals; gaps are not bridged. No old CO-only or CH4-only threshold is reused.

Stored contamination peaks describe full coverage before masking; scores use only retained information coordinates.

$$p_f(T)=\frac{1+\#\{T_{{\rm cal},f}\ge T\}}{40},\qquad p_{\rm robust}=\max_f p_f,\qquad p_{\rm robust}\le0.05.$$

The minimum attainable p is 0.025. For untied calibration scores, the robust 5% boundary is T>11.6518 (strictly greater than the largest second-highest score among the four groups). Decisions use the exact empirical count including ties, not this plot approximation. Fresh validation has 12 draws in each of six groups, including eta=0.5. Exact binomial 95% intervals are reported conditional on this fixed calibration. They are wide and do not establish a precisely controlled 5% false-alarm rate for arbitrary real atmospheric variability.

| Validation truth | Candidate flags | Fraction | Exact 95% interval |
|---|---:|---:|---:|
| eta=0.0, atmosphere | 0/12 | 0.0% | 0.0--26.5% |
| eta=0.0, combined | 0/12 | 0.0% | 0.0--26.5% |
| eta=0.5, atmosphere | 0/12 | 0.0% | 0.0--26.5% |
| eta=0.5, combined | 0/12 | 0.0% | 0.0--26.5% |
| eta=1.0, atmosphere | 0/12 | 0.0% | 0.0--26.5% |
| eta=1.0, combined | 0/12 | 0.0% | 0.0--26.5% |

## Injection recovery

The injected period is 47.664 h. Fixed-phase groups use the preceding contact phase; one group draws phase uniformly over the full orbit. All random-phase draws remain in the denominator, including zero-overlap configurations. Orbit agreement means a flagged candidate within 10% of the injected period and 0.05 phase cycles. It is a predeclared diagnostic, not a confidence interval or uniqueness criterion.

| Injection family | Candidate flags | Flag + orbit agreement | No-overlap draws |
|---|---:|---:|---:|
| combined_fixed_linear | 1/12 | 0/12 | 0 |
| clean_fixed_mid | 2/12 | 0/12 | 0 |
| combined_fixed_mid | 1/12 | 0/12 | 0 |
| combined_random_mid | 0/12 | 0/12 | 6 |
| combined_fixed_log | 1/12 | 0/12 | 0 |

The complete rates CSV includes exact 95% intervals for every fraction. In particular, zero successes out of12 still permits a population success fraction up to about 26.5% at the two-sided exact 95% upper endpoint; this pilot is not a strong upper limit.

## Numerical checks and interpretation

The nominal known-orbit residual norm under the expanded common null is 1.923, compared with about 2.012 in the preceding single-recipe/free-abundance local diagnostic. The null flexibility, two depth shapes, interpolation envelope and moving-geometry approximation have changed; this difference is not a new photon gain or loss alone.

Direct checks at both nominal endpoint spectra and an off-grid midpoint orbit give 0.087--0.088 noise-unit map errors and about 1.93--1.94% relative shadow differences. They pass, but are close to the pre-existing 2% spatial/moment tolerance and should not be described as exact moving shadows. The batched score agrees with explicit whitened/full-null-projected least squares within 2.47e-07. The held-out midpoint reference-compression error is at most 0.0032 noise units. Nonlinear patch spectra, finite stellar moments and interpolation approximations remain conditional modelling assumptions.

The preselected score-map example is contaminated midpoint injection draw0, not the best or most successful realization. Its replay reproduces the stored grid maximum. The colour map is a maximized score, not a posterior probability or confidence region.

These results should be used to assess whether a small mixed-opacity experiment recovers identifiable orbital structure under the adopted conditions, not to justify a larger favorable-population search merely because the local norm increased. A full joint nonlinear retrieval, target-specific instrumental treatment and independent spectroscopic line-position validation are outside this pilot.

## Implication for the referee response

We have now tested a small blind orbital search with a mixed CH4/H2O/CO atmosphere, nonlinear coherent patch variability, instrumental/contamination sensitivity assumptions, and an opacity-interpolation envelope. False alarms were recalibrated for the complete period, phase and interpolation search rather than inherited from the single-species diagnostics. The pilot does not demonstrate identifiable lunar orbits: no injected case passes both the candidate threshold and the predeclared orbital-agreement criterion. Consequently, favorable local signal norms must not be presented as blind orbital detections. The absence of flags in the small independent null validation is reassuring but is not a precise false-alarm certification.

Before expanding Monte Carlo, establish what additional independent information or explicitly justified external orbital constraints could break the observed period/phase ambiguity. More draws alone would refine the measured pilot rates, not increase the information in each observation. Any changed physical scenario, search bounds or detection rule requires a new protocol and new null calibration, not retuning this completed pilot.

## Figures

![Fresh null calibration](../outputs/mixed_recovery_calibration.png)

![Validation and recovery with finite-sample intervals](../outputs/mixed_recovery_rates.png)

![Orbital estimates versus injected truth](../outputs/mixed_recovery_orbits.png)

![Preselected phase-period search map](../outputs/mixed_recovery_score_map.png)

## Reproducibility

Configuration, calibration, validation/injection decisions and rates are versioned as `mixed_recovery_pilot_*.json/csv`. Seed63240 uses disjoint streams. Exact spectra and checkpointed trial JSONL remain in ignored output caches, pinned by the source and library manifests. The script refuses to resume if source/configuration changes. The preceding mixed, CH4, CO and multi-band experiments remain unchanged.
