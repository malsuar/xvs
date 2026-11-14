# Predeclared bright-host / low-gravity / large-moon pilot

This is a small synthetic-system experiment, not a population sweep, target
catalogue, forecast for the actual Kepler-1625 system, or evidence that its
candidate moon is real. Neptune-scale candidate radii motivate the radius
experiment only. The real candidate's existence is disputed; our bright solar
hosts and low-density planets are constructed analogues, not measured values.

## Systems fixed before recovery

Three solar-host,30-day,central four-hour transmission sequences:

| System | Mp [Mj] | Rp [Rj] | T [K] | veq [km/s] | Rmoon [Re] | Moon density [g/cm3] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bright Jupiter / Earth radius |0.7|1.1|640|12|1|3|
| Low-gravity / sub-Neptune |0.25|1.4|640|6|3|1|
| Low-gravity / Neptune radius |0.25|1.4|640|6|4|1|

The latter two share one recalculated host atmosphere, but have independently
recomputed lunar blocking geometry. They are joint favorable configurations,
not a factorial estimate of a unique causal mass effect. All have a=3Rp.
Masses follow the stated radius/density; period uses Mp+Mm, not Mp alone.
Instantaneous screens include collision, fluid Roche, Eggleton Roche lobes
containing BOTH bodies/the atmospheric domain, rotational breakup and a
conservative0.35 Hill limit. These do not establish formation, survival,
mass-radius evolution, atmospheric retention, or long-term binary stability.

## Important conditional-frame limitation

The experiment isolates atmospheric EXOVEL in a prescribed instantaneous
PLANETARY rest frame and centre track. It does NOT claim to model a full
massive-companion light curve or recover an unknown planet reflex trajectory.
The large case has a non-negligible mass ratio. We explicitly report its
reflex velocity and displacement, and do NOT present it as a test-particle
satellite or a complete instrumental feasibility forecast. Reflex correction
uncertainty, the companion's own stellar transit/stellar RM and a joint
photodynamical fit are separate required steps before target claims. No
injected phase/period is supplied to the atmospheric-shadow search.

## Physical atmosphere and computation

Recompute CO optical depths, saturation, slant columns and projected masks;
do NOT multiply the old moon residual by mass/radius/scale-height factors.
640K isothermal H/He (mu2.3),reference CO abundance1e-4,base pressure1mbar,
LTE12C16O/ExoMol,1km/s microturbulence,R100000,same4250--4400cm-1 window.
Use spherical hydrostatic pressure g(r) and local slant-height approximation,
not constant gravity over an extended low-gravity annulus. Outer domain24H at
Tmax720K;72 radial cells with4-point profile averaging,480 azimuths,16 exposure
nodes,257 lunar positions and160 geometric modes. Reuse the previous spectral
basis ONLY if new off-grid full-spectrum tests pass in physical noise units.
Spatial/time/domain refinements are independent checks, not extra selection.
Accelerate the molecular operator with geometric and spectral eigenspaces
retaining relative squared tails1e-12, computed over ALL physical library
nodes, never noisy trials. Revalidate the accelerated spectra before the
Monte Carlo run; this changes computation, not moon amplitude or noise.
Evaluate the atmospheric tensor spline through its exact local4x4x4 support
instead of a dense cardinal-node sum. Predicted fields and analytic derivatives
must agree with the original evaluator to1e-12 absolute flux. Development
timing checkpoints are not reused as calibrated trials; the final source and
procedure are fingerprinted and run from fresh, predeclared seed streams.
The full-grid score also uses vectorized accumulation only after asserting
unique orbit/time/limb rows. It must match the original repeated-index score
and blocking fractions on the full74752-orbit bank before production trials.

Atmospheric states span T0+-80K,CO1e-4/3..3e-4,wind+-1.5km/s. Five temporal
controls are fixed for every system (30 parameters). The previous3-control
and flat-noise pilots are comparisons, not identical observations. Opacity
and geometry approximations must be validated before Monte Carlo calibration.

## Counts and contamination

Use8m collecting area49m2,efficiency8%,K=6 andK=3. Adaptive detector schedules
must pass the same12900e linearity screen (peak/mean pixel factor2); supported
DITs are1.427,2,3,5,7,10,15,20,30,45,60s. Include explicit read overhead and
total live time within300s; no divided-noise or amplified-moon controls.
Add the previous physical PHOENIX/SkyCalc photon/sky/read/thermal/dark budget
and one-hour shared reference covariance. Brightness does NOT grant gain
without checking saturation/duty cycle. A39m/K6 information comparison may
be reported, but only8m K3/K6 receives this pilot calibration.

Retain the previous predeclared atmospheric wind-pulse and stellar/telluric
residual distributions. Stellar occultation depth is recomputed for each Rp;
it must not remain at the original1.1Rj value. Same solar stellar templates,
airmass1.3,PWV2.5mm,systemic offset zero,existing residual assumptions and
fixed transmission mask. Use ONLY the protected reduction with six fixed
spectral nuisance directions, specified before outcomes, and calibrate each
system/count scenario separately against all represented null families.

## Phase, recovery and false alarms

True period is Keplerian at3Rp. The fixed favorable phase places the moon
centre at r=Rp+5H at mid-transit, geometrically specified, NOT chosen by
maximizing a score. Uniform-phase injections remain in the denominator even
if no blocking occurs in four hours. Search ALL phase and the system's full
Roche/Hill-screened period interval:73x1024 grid,top3 refinements. Finite
algorithm, NOT a globally optimized nonlinear LRT or a posterior.

Seed63170;64 calibration nulls per family(atmosphere,stellar,telluric,combined),
32 independent held-out nulls per family,24 injections per group(no added
stellar/telluric at fixed phase,combined fixed phase,combined uniform phase).
Data are paired between brightness scenarios, NOT independent duplicates.
p=(1+count[null maxima>=observed])/65; take max p across the four null families.
Diagnostic alpha0.05,minimum p1/65,exact95% binomial intervals. No5sigma claim,
no post-hoc cuts, no favorable-model/minimum-p selection. Report candidate
fractions separately from orbital errors and known-orbit information.

References: [Teachey & Kipping2018](https://arxiv.org/abs/1810.02362),
[Heller & Hippke2023/2024](https://arxiv.org/abs/2312.03786),
[Kipping et al. reply2024](https://arxiv.org/abs/2401.10333). Their debate is
not settled by this synthetic EXOVEL experiment.
