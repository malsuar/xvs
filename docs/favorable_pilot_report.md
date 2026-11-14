# Bright hosts, low gravity and large companions: conditional EXOVEL pilot

## Main interpretation

This pilot tests three explicitly synthetic systems under count-based noise and independently calibrated false alarms. It is not a new population search, an occurrence prediction, or a forecast for the actual Kepler-1625 system. Candidate Kepler-1625 b-i motivates a Neptune-scale radius only; its debated status and inferred system properties are not adopted as known input values.

**The calculation isolates the atmospheric shadow in a prescribed planetary rest frame and centre track. It is not a complete massive-companion detection forecast.** Finite companion mass enters the relative Keplerian period; the planetary reflex signal is quantified but not injected/recovered as an additional discovery channel. This qualification is especially important for the largest case.

## Systems and instantaneous physical checks

All hosts are synthetic solar-type stars (solar mass/radius, 5700 K spectrum), with circular 30-day planetary orbits and a four-hour fully stellar-backed observing window. The atmospheric reference is 640 K, cloud-free H/He, CO mixing ratio 1e-4 and a 1 mbar reference pressure. The orbit is aligned and circular, projected spin is equator-on, and a=3 Rp. Changing low gravity and satellite radius also changes the spin and orbital dynamics: this is a joint favorable comparison, not a factorial causal estimate.

| System | Mp [Mj] | Rp [Rj] | Moon radius [Re] | Moon mass [Mj] | Mm/Mp | g [m/s2] | H [km] | Period [h] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| bright_jupiter_earth | 0.70 | 1.10 | 1 | 0.00171 | 0.0024 | 14.34 | 161.3 | 21.21 |
| lowg_subneptune | 0.25 | 1.40 | 3 | 0.01541 | 0.0616 | 3.16 | 731.8 | 49.52 |
| lowg_neptune_radius | 0.25 | 1.40 | 4 | 0.03652 | 0.1461 | 3.16 | 731.8 | 47.66 |

Moon masses follow the declared bulk densities (3 g/cm3 for the Earth-radius body, 1 g/cm3 for the larger companions), not a radius-to-mass inference from Kepler-1625. The 4 Re case is therefore about 11.6 Earth masses, not an assumed measured Neptune mass. Reference rotation is 12 km/s; both low-g cases use 6 km/s. Spin/critical-spin squared is about 0.11--0.13, not beyond breakup, but rotational flattening and latitude-dependent effective gravity are still absent.

Every injection passes collision, fluid-Roche, both-body Roche-lobe, atmospheric-domain and conservative 0.35-Hill screens. These instantaneous checks are NOT proof of formation, age-dependent radius, atmospheric retention, long-term stability or tidal survival. The period search respects each case's own limits and uses Mp+Mm rather than a test-particle mass.

| System | Search separation [Rp] | Planet reflex semi-amplitude [km/s] | Planet displacement [Rp] | Pmoon / 4 h |
| --- | ---: | ---: | ---: | ---: |
| bright_jupiter_earth | 1.506--7.631 | 0.047 | 0.007 | 5.30 |
| lowg_subneptune | 1.986--4.336 | 0.614 | 0.174 | 12.38 |
| lowg_neptune_radius | 2.231--4.448 | 1.402 | 0.382 | 11.92 |

The largest companion has Mm/Mp~0.15, a reflex velocity around 1.4 km/s and a centre displacement around 0.38 Rp. These are NOT negligible. Unknown reflex correction, a joint photodynamical ephemeris, the companion's own stellar transit/stellar RM and its atmospheric/emission spectrum must be included before interpreting this as a real binary-planet observation. Here an opaque effective lunar disk and a known planetary frame isolate the specific EXOVEL component.

## Recomputed signal, not an amplitude multiplier

The libraries recompute LTE CO Voigt opacity, abundance saturation, slant columns, angular/radial blocked fractions, stellar continuum weighting, Doppler shifts, the R=100000 LSF and five-minute exposure averages. Spherical hydrostatic pressure and g(r) replace a constant-g extrapolation over the extended atmosphere. The local Gaussian slant-column approximation and the prescribed isothermal/CO chemistry remain model assumptions. No artificial line count, amplified lunar template or divided-noise control is used.

Numerical choices are 72 radial cells with four-point profile averaging, 480 azimuths, 257 projected lunar positions and 16 exposure nodes. Direct uncompressed off-grid spectra are checked against the reused 128-column spectral basis. Independent radial, combined angular/radial/time and outer-boundary refinements pass the fixed gates: map error <0.1 actual-noise units and shadow relative changes <2%. The actual changes are tabulated in the validation JSON files and shown in the numerical figure.

The molecular shadow operator is accelerated using physical-node eigenspaces with squared tails <=1e-12, followed by direct-spectrum revalidation. Atmospheric local-support splines are algebraically equivalent to the previous cardinal evaluator; full-grid vectorized scores are checked against the original scatter implementation. These are computational changes, not selection or physical signal gains.

## Photon budget and local information

The same 8 m / 49 m2, 8% efficiency, physical PHOENIX/SkyCalc, photon/sky/thermal/dark/read model is used for K=6 and K=3. A 12900 e linearity screen, peak/mean pixel factor 2, supported DITs, 2 s/read overhead and 30 s/nod allocation determine the schedule BEFORE outcomes. A one-hour shared reference contributes the exact I+11^T/12 time covariance. The efficiencies, PSF/extraction and overheads remain scenario assumptions, not a certified ETC forecast.

| Brightness | DIT [s] | Reads | Live time / cadence [s] | Peak e/pixel/read | Median bin noise [ppm] |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8m_K6 | 30 | 8 | 240 | 10892 | 1805.9 |
| 8m_K3 | 2 | 67 | 134 | 11508 | 606.2 |

Brightness gains are therefore limited by detector duty cycle: K=3 gains about 3, rather than the ideal fixed-exposure factor 3.98, in local S/N. A 39 m/K3 extrapolation with this same detector configuration has no supported linear DIT and is not credited as a feasible gain. We do not invent a faster readout or a spatial-spreading mode.

| System | Intrinsic peak [ppm] | Full residual norm, K3 | Local kinematic norm, K6 | Local kinematic norm, K3 |
| --- | ---: | ---: | ---: | ---: |
| bright_jupiter_earth | 5.44 | 0.064 | 0.020 | 0.059 |
| lowg_subneptune | 104.78 | 2.456 | 0.432 | 1.286 |
| lowg_neptune_radius | 140.70 | 3.597 | 0.490 | 1.461 |

These norms are physical model separations at a reference atmosphere and a geometrically predeclared favorable phase, NOT discovery significance, expected recovery at random phase or a calibrated p-value. The kinematic norm projects out the local atmospheric Jacobian, so a large peak need not carry uniquely lunar information. The fixed phase places the lunar centre at Rp+5H at mid-transit; it is not chosen by maximizing the score.

The largest case increases the local kinematic norm by 24.7 relative to this pilot's reference, but remains below 5. Holding this band, geometry and spectral noise shape fixed, a local norm of 5 would require a median noise near 177 ppm. That is a noise-equivalent requirement, NOT a realizable exposure prescription or five-sigma threshold.

For that case, the full norm 3.60 becomes 1.46 after the atmospheric tangent projection. About 83.5% of its squared noise-weighted norm lies in the local atmospheric nuisance subspace. This is model degeneracy, NOT a loss of photons or an attenuation of the physical moon signal.

## Independent calibration and recovery

There are 2736 searches over 1368 underlying paired realizations. Each system/brightness condition has 64 null calibrations per family, 32 independent validation nulls per family, and 24 injections per group. K=3 and K=6 are paired, not independent duplicate observations. All three systems and every random-phase injection remain in the results; no favorable outcome selects the sample.

The protected reduction uses six fixed spectral nuisance directions, just as in the preceding observing pilot. Stellar residual depth is recomputed for each planet radius. Atmospheric fitting uses five temporal controls (30 parameters) for every case; this differs from the preceding three-control experiment. The 73x1024 period/phase bank and three local refinements remain. The reported statistic is the maximum bounded efficient-score gain, not a globally optimized nonlinear LRT.

For each condition we compare atmosphere-only calibration with the maximum empirical p over atmosphere/stellar/telluric/combined null families. p=(1+count[Tnull>=Tobs])/65, diagnostic alpha=0.05; minimum p=1/65, never zero. Neither this sample nor its p resolution permits a five-sigma discovery claim. Calibration is conditional on the fixed host, spin, radius, observing setup and represented contaminant distributions. It does not include a search over companion radius or a survey-wide choice among all configurations.

### 8m_K6

False candidates in independent no-moon validation, all-null calibration.

| System | Atmospheric controls | Stellar | Telluric | Combined |
| --- | ---: | ---: | ---: | ---: |
| bright_jupiter_earth | 2/32 | 4/32 | 0/32 | 1/32 |
| lowg_subneptune | 0/32 | 0/32 | 0/32 | 1/32 |
| lowg_neptune_radius | 1/32 | 3/32 | 2/32 | 0/32 |

Injection candidate flags, all-null calibration; these are NOT correct-orbit recoveries.

| System | No added stellar/telluric, fixed phase | Combined, fixed phase | Combined, uniform phase |
| --- | ---: | ---: | ---: |
| bright_jupiter_earth | 0/24 | 1/24 | 2/24 |
| lowg_subneptune | 0/24 | 0/24 | 0/24 |
| lowg_neptune_radius | 1/24 | 0/24 | 1/24 |

### 8m_K3

False candidates in independent no-moon validation, all-null calibration.

| System | Atmospheric controls | Stellar | Telluric | Combined |
| --- | ---: | ---: | ---: | ---: |
| bright_jupiter_earth | 2/32 | 2/32 | 0/32 | 1/32 |
| lowg_subneptune | 1/32 | 1/32 | 0/32 | 1/32 |
| lowg_neptune_radius | 2/32 | 3/32 | 1/32 | 1/32 |

Injection candidate flags, all-null calibration; these are NOT correct-orbit recoveries.

| System | No added stellar/telluric, fixed phase | Combined, fixed phase | Combined, uniform phase |
| --- | ---: | ---: | ---: |
| bright_jupiter_earth | 0/24 | 1/24 | 2/24 |
| lowg_subneptune | 2/24 | 1/24 | 0/24 |
| lowg_neptune_radius | 2/24 | 0/24 | 1/24 |

Zero flags among 32 nulls still has a 95% upper bound of 10.9%. Exact binomial intervals accompany every rate in the numerical table and figure. Candidate fractions must be compared with the corresponding null rates; maxima are not confidence regions for period or phase.

There were 263 seed refinements without reported convergence out of 8208; the best computed value/grid fallback is retained identically in calibration and testing. No failed seed is dropped. The maximum difference between nonlinear-null starts is 0.5118 in chi2, with 43 cases above 1e-3. This is a calibrated finite algorithm, not proof of a continuous global maximum.

## What this does and does not establish

The completed trial does not demonstrate high recovery in the count-based scenarios. At K=3, the three combined-contamination fixed-phase groups produce respectively 1/24, 1/24, 0/24 all-null candidate flags. In the groups without added stellar/telluric residuals they produce 0/24, 2/24, 2/24. These small candidate fractions do not establish a clear excess above the represented false-candidate rates; no successful orbital population can be inferred from the selected maxima.

Low gravity and a larger opaque companion can substantially increase the intrinsic missing-absorption signal. That does not imply an equally large gain after fitting temperature, CO abundance and wind, nor after paying the unknown-orbit search penalty. Brightness also strengthens the statistical importance of fixed fractional stellar/telluric residuals. Thus favorable peak depths or local Fisher norms cannot replace calibrated injection/recovery.

Before another population sweep, use recovery probability at a controlled false-alarm level, marginalized over phase, and specify an achievable instrument/target combination. A target forecast for a Neptune-scale companion additionally needs its full stellar/atmospheric transit, an uncertain reflex/centre trajectory, radius/mass/spin uncertainty and long-term dynamical/thermal consistency. The present planet-frame experiment is an upper-level conditional component test, not evidence that those omissions are harmless.

The inherited observing surrogate adds normalized residuals after instrumental binning rather than multiplying all high-resolution spectra before the LSF. PHOENIX surface flux is a local-profile surrogate, not a full mu-resolved CLV/spot model; residual amplitudes are sensitivity hypotheses, not measured pipeline accuracy. Shared-reference photon covariance is included, but arbitrary reference systematics are not. These limits remain even if an injection happens to be flagged.

## Referee-response wording

We extended the controlled recovery tests to three explicitly synthetic bright-host configurations, including lower-gravity giant planets and sub-Neptune/Neptune-scale opaque companions. We recalculated molecular opacity, hydrostatic columns and lunar blocking geometry, retained finite companion mass in the relative period, and checked numerical convergence against direct spectra. The brighter-star scenarios include detector linearity, duty cycle and finite-reference noise, rather than an artificial reduction of the noise. Period and phase remain unknown in the search; independent stellar/telluric/atmospheric controls calibrate the false-alarm rate separately for each condition. We report candidate-flag fractions separately from orbital recovery and local information. These are conditional planetary-frame tests, not forecasts for Kepler-1625 b-i; in particular, the non-negligible reflex motion and the large companion's own transmission/stellar occultation require a joint model before target-specific claims.

## Reproduction and assets

See `favorable_pilot_protocol.md`, the README commands, the three frozen configs and the manifest. Numerical outputs include system properties, physical/noise information, calibration maxima, decisions, rates with confidence intervals, numerical checks and source/library hashes. The original population selections were not modified.

- `outputs/favorable_pilot_physics.png/pdf`: gravity/scale height, detector budget, full versus kinematic information, reflex scales.
- `outputs/favorable_pilot_numerics.png/pdf`: direct spectral and mesh/domain checks.
- `outputs/favorable_pilot_maps.png/pdf`: intrinsic shadows at a common CO line; independent physical color scales.
- `outputs/favorable_pilot_recovery.png/pdf`: held-out false alarms and injection flags with exact intervals.
- `outputs/favorable_pilot_null_tails.png/pdf`: search-maximum tails at K=3; horizontal0.05 is diagnostic.
- `outputs/favorable_pilot_orbits.png/pdf`: period/phase estimator errors, not posterior regions.

Candidate context: [Teachey & Kipping2018](https://arxiv.org/abs/1810.02362), [Heller & Hippke2023/2024](https://arxiv.org/abs/2312.03786), [Kipping et al.2024 reply](https://arxiv.org/abs/2401.10333). Observing sources and model provenance are in `data/observing/README.md` and the preceding observing report.
