# Local molecular screening inputs

`crires_coverage.json` records non-vignetted detector intervals exported from
ESO-254264 P116.1, Table 20, with the source URL and PDF checksum. Values are
vacuum wavelengths in nm; missing intervals remain missing in the calculation.

`raw/` is deliberately ignored. It contains public HITRAN line snapshots,
ExoMol partition sums, an additional short-H PHOENIX crop and ESO SkyCalc
requests/results. Their exact hashes and source URLs are pinned in
`docs/species_screen_inputs.json`. They retain their original attribution and
terms, not the software license. No registered HITEMP files or credentials are
stored. The frozen manifest's historical phrase "measured-line" describes the
public standard catalog, not exclusively laboratory-measured transitions.

Use `scripts/fetch_species_screen.py` to obtain/verify the inputs. It refuses a
changed snapshot rather than silently overwriting the previous experiment.
An upstream data update therefore requires an explicit new experiment and
provenance record. A fresh checkout also requires the preceding CO ExoMol data,
PHOENIX crop and direct geometry, as described in the main README.

The 640 K H2O/CH4 completeness gate is **not passed**. These provisional results
must not be presented as a hot-complete spectrum or calibrated detection.

The subsequent `ch4_hargreaves_k2148.npz` crop is a separate public opacity
reference obtained from the officially linked petitRADTRANS Keeper share.
It is not a raw registered HITEMP line file. Its schema, native temperature
and pressure nodes, source content ETag, HTTP range checksums and crop SHA256
are pinned in `docs/ch4_opacity_reference.json`. The cross-check report
quantifies differences from the frozen screen without rewriting those inputs
or claiming absolute completeness or experimentally validated line positions.

`h2o_pokazatel_k2148.npz` is the corresponding public pRT warm-water crop for
the mixed-atmosphere experiment. Its original source/schema, content ETag,
partial-download checksums and exact crop hash are recorded in
`docs/mixed_species_water_reference.json`. It is not the older public HITRAN
water snapshot. The 666 K nominal water spectrum is interpolated, not a native
table node; source and interpolation controls remain explicit in the report.
