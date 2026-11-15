# Predeclared CO multi-band pilot

This extension compares K (4250--4400 cm-1), K+M (adding 2050--2220 cm-1),
and H+K+M (adding 6000--6250 cm-1) for the previous lowg_neptune_radius
system at K=3. These are three CO vibrational bands, NOT three molecules.
CO abundance, temperature and signed wind remain bounded, nonlinear and
temporally coherent; no fixed band ratios are fitted independently to a moon.
Chemistry remains prescribed CO/H-He, without water, methane, clouds or CIA.

Host, satellite mass/radius, known planetary rest frame and geometric contact
phase remain as in the favorable pilot. The same 4 h central window and
48 five-minute exposures are used. Nulls and uniform-phase injections retain
every realization. No radius, phase or outcome selects the systems or bands.

K is the old physical library and old sky spectrum. New H/M opacity is
computed from the same ExoMol CO transitions, LTE populations and H2
broadening, not repeated or rescaled K lines. Independent padded PHOENIX and
SkyCalc inputs are required. Deep telluric/stellar bins are excluded before
observations. Each band has its own LSF, fixed nuisance spectra and counts.
Derivatives and shifts must never cross a spectral gap.

The combined conditions explicitly assume three independent simultaneous
arms, with 8% efficiency per disjoint wavelength band and separate detectors.
This is a conditional multi-arm benchmark, NOT an available CRIRES+ mode or
a certified ETC prediction. A single-arm instrument must divide observing
time or obtain additional transits; it cannot claim this gain for free.
Every arm screens total source+sky+thermal+dark charge against 12900 e/pixel,
using the inherited conservative peak/mean factor 2 and supported DITs.
The longest linear DIT is selected before results. Overhead is 2 s/read
plus 30 s/nod per five-minute cadence. Invalid modes are rejected.

Photon/sky/thermal/dark/read noise and one hour of shared out-of-transit
reference are retained. Reference covariance is I+11^T/12 per spectral bin.
Different wavelength photons have independent shot noise, while stellar,
telluric and planetary time histories are shared across bands, not averaged
down as independent weather. Post-correction residual amplitudes remain
sensitivity assumptions rather than measured reduction performance.

For EACH coverage: 64 calibration nulls per atmosphere/stellar/telluric/combined
family; 32 independent validation nulls per family; 24 injections per
clean-fixed/combined-fixed/combined-uniform-phase group. All coverage
conditions use paired underlying realizations. Period/phase search retains
73x1024 templates plus three refinements. Robust empirical p is the maximum
over the four null-family tails, (1+n_above)/65, alpha=0.05. Calibrate every
coverage separately; do not transfer the old K threshold or combine p-values.
These trials cannot calibrate five-sigma tails or selection of a preferred
coverage after inspecting results. Orbital maxima are not posterior regions.
As a separate predeclared descriptive check, count flagged injections with
period error <=10% and circular phase error <=0.05 cycle. This is an estimator
accuracy diagnostic, NOT a posterior confidence region or an extra sample cut.

Before calibration, require independent off-grid direct-spectrum errors below
0.1 noise-weighted norm, validate spectral basis/shift padding, and verify
K agreement with the preceding pilot. If interpolation fails, refine the
physical grid before running the frozen experiment; never retain only
successful trials. Full source/library/input hashes accompany the outputs.

Exact PHOENIX/ESO input crops are subsequently archived as compressed numeric
byte arrays for reproducibility; this does not modify the spectra or noise
used in any frozen trial. A live service returning different inputs must fail
the pinned integrity checks rather than silently update the experiment.
