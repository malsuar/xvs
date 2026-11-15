# Pre-Monte-Carlo species and coverage screen

No new recovery simulations, false-alarm estimates or population cuts are
introduced. The same synthetic lowg_neptune_radius system and known
planetary frame/phase are retained. These are conditional local information
diagnostics, not discovery significances or target forecasts.

Compare actual CRIRES+ H1567 and K2148 settings, with their detector/order gaps
and without vignetted orders, from ESO-254264 P116.1 Table20 (valid P117/P118).
No simultaneous H/K/M collection is assumed. Fixed R=80000 is a conservative
working resolution, not a measured LSF for a proposed observation. Use the
existing 49 m2,8% efficiency, supported DITs,12900 e/pixel linearity ceiling,
2 s/read +30 s/nod overhead and one-hour finite reference noise assumptions.
Screen K=3 and4 readout feasibility before selecting a valid comparison.

CO uses the existing LTE ExoMol catalog. H2O/CH4 use a pinned public
HITRAN standard-catalog snapshot rescaled with ExoMol partition sums. This is
explicitly NOT HITEMP and NOT certified complete at640 K. A cold-list
result is not a guaranteed lower bound on S/N because missing opacity can
change saturation and degeneracy. No H2O/CH4 recovery is authorized until
hot-line completeness, line positions and mixture effects are validated.
Never bypass the registered access required for HITEMP downloads.
HITRAN combines measured, theoretical and semi-empirical parameters; the
historical "measured-line" label in the frozen manifest is not a claim that
every transition was measured experimentally.

Single-trace-species atmospheres are evaluated separately, not added as
independent replicas. Baseline mole fractions are CO=1e-4,H2O=5e-4,CH4=1e-4;
test /3,1,x3 abundance, and relative log-wavenumber offsets -30,0,+30 km/s.
Use seven one-factor-at-a-time cases: the baseline, abundance /3 and x3,
temperatures560 and720 K, and offsets -30 and+30 km/s. This is not a full
factorial search or an optimized best-case selection. Effective R=80000 bins
contain ten pixels (relative to eight at the preceding nominal R=100000),
which is included consistently in read/dark noise and linearity checks.
These are sensitivity hypotheses, not equilibrium-chemistry predictions.
Atmospheric uncertainty includes separate limb temperature, log abundance,
signed wind and microturbulent width, with five coherent temporal controls.
The local derivatives are finite-difference physical spectra, not copied
templates. Also remove a freely varying common line-depth template as a
conservative test of kinematic rather than scalar-depth information.

Use Voigt opacity, spherical hydrostatic columns and the previously validated
projected annular geometry. Unlike the earlier post-correction surrogate,
apply stellar x telluric weighting before the LSF and detector-bin integration
in the local forward operator. Keep the distinction in comparisons: changes
from the previous norm are not attributable to species coverage alone.
Test pressure interpolation, fine spectral sampling, derivative step and
geometrical compression before using a numerical ranking.

Rank configurations by their local information and sensitivity, not maximum
peak depth. An apparent improvement must survive atmospheric/depth projection,
supported readout, actual coverage and numerical checks. A promising screen
is motivation for calibrated recovery, never a substitute for it. Record an
explicit no-go when instrumental or spectroscopic quality gates fail.
