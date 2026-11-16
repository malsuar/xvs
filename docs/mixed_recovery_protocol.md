# Small mixed-atmosphere recovery pilot

Freeze this design before observing recovery outcomes. Keep the synthetic
lowg_neptune_radius system, 666 K, K2148, K=4 counts, 48 five-minute cadences,
shared reference noise and atmospheric abundances of the mixed-species report.
No brighter host, larger companion, hand-picked noise seed or event-only
denominator is introduced.

Search the complete instantaneous Roche/Hill-allowed period range (including
the companion mass through Kepler's law), 73 logarithmic period samples and
1024 uniform phases. Refine three distinct grid peaks with the existing
SystemBank optimizer; keep failed refinements and their grid fallback.
Signal amplitude is constrained to [0,1]. This is an empirically calibrated
conditional moving-shadow score, NOT a global nonlinear likelihood ratio.

Fit an unbounded local atmospheric null with independent molecular abundances,
common limb temperature, and molecule-dependent wind/width contrasts, five
temporal controls per limb. Include both interpolation-endpoint Jacobians,
their reference-spectrum difference and two free depth shapes per exposure.
Search both physical interpolation-endpoint lunar templates, taking the larger
statistic. Recalibrate that entire procedure, including the interpolation and
period/phase choices; do not reuse previous CO or CH4 thresholds.

Use exact mixed-opacity spectra for nominal 666 K and two predetermined
nonlinear weather anchors: 646 K with abundance factors (0.7,1.3,1.15),
wind -0.2 km/s and micro-width 0.9 km/s; 686 K with factors (1.3,0.7,0.85),
wind +0.2 and width 1.1. Water/CO wind contrasts are (+0.1,-0.1) and
(-0.1,+0.1), respectively; width contrasts (+0.05,-0.05) and (-0.05,+0.05).
Generate coherent positive patch-area mixtures of those complete spectra per
limb, not merely first-order atmospheric perturbations. Use the same patch
weights for their planetary spectrum and lunar imprint. This describes a
conditional patchy-atmosphere stress test, not an equilibrium population or a
fully nonlinear retrieval of a single homogeneous atmosphere.

Generate interpolation endpoints eta=0/1 independently of the recovered
endpoint; validate additionally at eta=0.5, obtained by averaging cross sections
BEFORE saturation, not by averaging endpoint fluxes. The midpoint is held out
of the fitted atmospheric/spectral basis; check its compression/approximation
error separately. Interpolation is a model-uncertainty envelope, not a posterior
on the true molecular opacity.

Calibrate 39 independent nulls for each of four groups: eta=0/1 times weather
alone or weather+stellar/telluric residuals. Validate on 12 fresh draws for each
of six groups (eta=0/0.5/1 times those two contamination families). Inject 12
draws each for clean-midpoint fixed phase, contaminated fixed phase at each of
the three eta values, and contaminated uniform-random phase at eta=0.5.
Total: 288 data realizations, 576 interpolation-specific orbital searches.
Seed 63240 with disjoint calibration/validation/injection streams. Resume
only if configuration/source/inputs agree exactly.

Use the preceding contamination sensitivity ranges, not a new ETC claim:
stellar residual retention 3--15%, telluric optical-depth error 0.1--0.5%,
wavelength drift 3--15 m/s, coherent 0.7 h weather. Preserve the same realization
across all detector intervals and actual gaps. Photon noise is drawn once per
retained information coordinate, with the exact shared-reference covariance.

Empirical p=(1+#calibration>=statistic)/(39+1); robust p is the maximum across
the four null families. Flag at p<=0.05, with minimum attainable p=0.025.
Report exact binomial 95% intervals and the coarse pilot resolution. Count all
random-phase injections, including zero-overlap cases. Orbit agreement is only
a diagnostic: a flagged candidate within 10% period and 0.05 phase cycles.
Do not equate a candidate flag with recovery of the correct moon orbit.

Before calibration require direct fixed-phase agreement, off-grid moving
shadow/stellar-moment controls, compression errors below 0.1 noise units,
and explicit-versus-accelerated score agreement. Preserve old source/results.
