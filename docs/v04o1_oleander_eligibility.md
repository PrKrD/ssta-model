# V04-O1 — Oleander observational eligibility

**NO-GO.** No profile intersects the frozen deep rapid-obduction cells or their
nearby slower controls. Other deep cells have useful vertical sampling, but
all matches come from one 2018 trajectory. The targets were not moved.

## Source and measurement conventions

The input [oleanderAdcp75kHz_20d6_2a66_66c9.nc](../data/raw/oleanderAdcp75kHz_20d6_2a66_66c9.nc)
is under /Users/keisha/Desktop/ssta-model/data/raw, **27,451,148 bytes**, with
SHA-256 **4374b5e00acfbb6f688aa3e03e01ec1064dfaf79453e9480007dc0262e4defce**,
identical before and after the check. These data were collected and made
available by the Oleander Project and the national programs contributing to it.
[Official ASU BIOS documentation](https://www.bios.asu.edu/oleander/data/adcp-velocity-data)
identifies the 75 kHz export as processed and quality-controlled trajectory
profiles. File metadata identifies an RDI Ocean Surveyor OS75, GPS positions,
CODAS/pycurrents processing and manual review. Eastward u and northward v are
sea-water velocities in m/s, distinct from the separate ship-motion fields.
They are **total currents**, potentially including Ekman, tidal, inertial and
other ageostrophic motions. The export does not establish a per-bin standard
error, a velocity-reference/drift uncertainty or a specific detiding correction.

The flat NetCDF has 240,700 rows, 2,407 distinct profile IDs with 100 row slots
each, and character dimensions for the identifiers. Depth is bin centre in
metres, positive down. Ancillaries include heading, ship velocity, transducer
temperature, ping count, signal amplitude and percentage-good pings. The
transducer reading is not a water-column temperature profile; no salinity or
depth-resolved water temperature is supplied. The [exact schema and metadata](../runs/scientific_analysis/v04o1_oleander_eligibility/schema.json)
record the dimensions, variables, attributes and fill values.

| QC code | Meaning | Rows |
|---|---|---:|
| 0 | Good bin | 28,758 |
| 1 | Bad bin | 118 |
| 2 | Low percent | 76,860 |
| 4 | Below bottom | 24,574 |
| 9 | Missing | 110,390 |

Each component has 211,942 missing rows. The paired finite QC-0 velocities
with finite depth occur in 980 profiles. Bin centres in the file span
14.42–813.98 m; **actual paired QC coverage** is 19.67–653.96 m.
Instrument range and row slots are not evidence of valid coverage.

## Frozen populations and eligibility screen

The [configuration](../configs/v04o1_oleander_eligibility.toml) uses original
bilinear E3 core and North Atlantic mask, effective H ≥150 m, primary
relaxation <7 days, and inclusive secondary <30 days. Slower references
require positive obduction, relaxation ≥30 days and a centre within 150 km
of a primary centre, before using any track data. Actual profile positions
are assigned to half-open cells; the bounding rectangle of the route is
not an intersection. Original local native H is separately sampled from
the containing active 0.25° cell. Neither geography is an Argo footprint.
V04-H/H2's conditional reference limitations still apply, and V04-N's
H-linked response does not justify moving the original targets.

A preliminary repeated pilot needs six usable trajectories, at least three
seasons and two years, with at least three eligible profiles per
cell–trajectory visit. These descriptive floors prevent one crossing or
season standing in for repeated coverage. A usable profile must directly
sample ≥75% of native H in adjacent good intervals and bracket H with
QC-0 observations of both components. Intervals touching missing bins or
wider than 1.5 times nominal spacing do not count as sampled. Reach ≥50 m
below H is separately recorded. A continuous-span transport candidate
also needs no internal gap and reach to H + 50 m; even then the unmeasured
near-surface layer remains unmeasured. The B0 window is assessed separately;
the subset fails even the broader all-date screen.

## Actual overlap, visits and usable depth

| Original population | Frozen cells | Intersected cells | Position profiles | Distinct trajectories | Feb 2008–Jan 2013 profiles |
|---|---:|---:|---:|---:|---:|
| North Atlantic deep | 4,299 | 12 | 782 | 1 | 0 |
| Deep <7 d | 8 | 0 | 0 | 0 | 0 |
| Deep <30 d | 99 | 0 | 0 | 0 | 0 |
| Nearby slower deep | 14 | 0 | 0 | 0 | 0 |

Actual positions lie at **32.5042–40.6504°N, 74.0872–64.5173°W**.
Actual profile time coverage (UTC, displayed to seconds) is **31 May
2018 00:02:32 to 7 June 2018 12:54:10**. Cruise 1962
(20180525_OL1962) contributes 258 May/MAM profiles; cruise 1963
(20180601_OL1963) contributes 2,149 June/JJA profiles; 2018 is the sole
year. All 782 deep-cell hits are cruise 1963 on **3–5 June**. Each of the
12 cells has one distinct trajectory visit, not one visit per profile/day.
Exact per-cell, trajectory and date counts are in the
[coverage summary](../runs/scientific_analysis/v04o1_oleander_eligibility/coverage_summary.json).

Of the 782 deep-position profiles, **309** have paired good bins; 473
have none. All 309 bracket native H and reach ≥50 m below it. Their
shallowest bin is **29.95 m** and deepest good bins span
**573.95–637.95 m**. The nominal spacing is **16 m**. Directly sampled
adjacent intervals cover **79.66–84.01%** of native H (median **83.31%**).
Twenty-five profiles have internal bad or missing bins between valid ones
(up to three); **284** meet the continuous-span candidate screen. None
observes the full layer from the surface. Native H is available for all
deep matches; 25 good profiles have local native H below 150 m, even
though their E3 effective H is ≥150 m. The [matched-profile table](../runs/scientific_analysis/v04o1_oleander_eligibility/matched_profiles.json)
retains exact depth spans, gap flags and both H values.

## Decisions and evidence

- **Deep rapid-obduction comparison — NO-GO:** zero primary or secondary
  intersections even without the B0 window constraint.
- **Deep slower-obduction reference — NO-GO:** zero frozen-control
  intersections. Other deep cells on a single trajectory cannot replace them.
- **Independent fixed-layer transport-divergence validation — NO-GO:**
  a ship line is not a coeval two-dimensional survey of all four cell-face
  transports. No velocities were compared to the model, no observational
  spatial derivatives were taken, and no exchange rate was estimated.

[Geographical figure](../runs/scientific_analysis/v04o1_oleander_eligibility/geographical_coverage.png) ·
[Vertical and temporal figure](../runs/scientific_analysis/v04o1_oleander_eligibility/vertical_temporal_coverage.png) ·
[Frozen predeclaration](../runs/scientific_analysis/v04o1_oleander_eligibility/predeclaration.json) ·
[Exact cell centres, bounds and rates](../runs/scientific_analysis/v04o1_oleander_eligibility/frozen_cells.csv).
The final run took **1.75 s** internally and occupied **1,615,401 logical
bytes** at measurement; including preserved initial attempts remains below
50 MB. The initial depth guard exposed missing bin centres, which are not
treated as measured intervals. The full-region map revision left the frozen
cells and matched profiles byte-identical. Two focused tests passed.
Reproduce with the [diagnostic entry point](../experiments/check_v04o1_oleander.py)
and an empty output directory. No model states advanced, and no datasets
were acquired or restored.

**Recommendation: close the Oleander investigation for this pilot.**
