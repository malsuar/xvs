# Fixed 666 K mixed-atmosphere diagnostic

No new population selection, phase optimization, recovery trials or false-alarm
calibration. Retain the K2148 intervals/gaps, synthetic low-gravity companion
system, known planetary frame, K=4 brightness, R=80000, cadence/exposure,
geometry and reference-noise budget of the previous CH4 opacity audit.

Use CH4 Hargreaves/pRT, H2O POKAZATEL/pRT and the preceding CO ExoMol LTE input.
Sum abundance-weighted cross sections BEFORE Beer-Lambert saturation. Baseline
mole fractions are CH4=1e-4, H2O=5e-4 and CO=1e-4, with fixed H/He mean molecular
weight 2.3 (trace-species approximation, not chemical-equilibrium composition).
CH4 has a native 666 K opacity node. H2O is interpolated between 600 and700 K;
this is explicitly not a native-node mixture for all species. Compare linear
opacity/T and log opacity/inverse-T interpolation for both tabulated sources.
Temperature derivatives still use off-node spectra. No absolute completeness
or experimental line-position certification is claimed for this mixture.

Primary atmospheric controls have independent log abundances per molecule and
limb, a shared temperature, shared bulk wind and shared microturbulent width
per limb, each with five temporal controls: 60 columns for the mixture versus
40 for CH4 alone. Temperature is not independently assigned to molecules of a
single hydrostatic atmosphere. A nested sensitivity control adds H2O/CO wind
and width contrasts relative to CH4 (100 columns). Also show fixed abundance
ratios with a common composition scale (40 columns), solely to quantify the
cost of independently unknown abundances. These are unbounded local tangent
projections, not posterior intervals or bounded nonlinear retrievals.

Retain the free scalar line-depth control per exposure in every comparison.
Recalculate both lunar signals AND atmospheric derivatives from the same
mixture. Do not add single-species norms or treat the same photons as three
independent observations. A sum of separately saturated spectra may be shown
only as an explicitly incorrect negative control.

Validation includes pure-species limits, overlap/saturation identities,
preservation of the frozen forward operator and CH4-only result, numerical
fine-spectral/pressure controls, halved derivative steps and nested projection
checks. Use the preceding 0.1 noise-unit numerical map and 2% derivative-step
tolerances. These do not certify spectroscopy or calibrated detectability.
