# A03 — What is missing at each spatial and temporal scale?

**28 December 2026 · offline historical diagnosis · legacy trajectories**

The Q3 B0 proxy retained **5.42% of mapped spatial departure variance**, not
5.42% of its amplitude. Departures accounted for **94.56% of the local
variance gap**. Even the least favourable year omission across both supports
gave 90.69%. The model did not reliably locate and time these contrasts.
The apparently much better box mean is neither typical of all regions nor
evidence of adequate variability at the scales inside the box.

The longer comparison identifies a joint target: **subannual variability
lost on averaging from 1° to 4°**, particularly in deep layers. But smoothing
does not eliminate the discrepancy. At 8° the largest absolute remaining
all-cell band deficit is in the two slowest bins. These are finite-record
comparisons, not an attribution to a process or an estimate of decadal climate.

## Identity, target and reproduction

Starting point: accepted A02c HEAD `1e45ac579c4cf26bc387349c912f53180186e062`,
**not** the operator that made B or L. See [A02c](a02c_connectivity_trajectory_sensitivity.md)
for the separate corrected B sensitivity, not substituted here or extrapolated
to L. A01b selection/cache protections stand. The [plan](../configs/a03.toml)
and [frozen declaration](../runs/a03/declaration.json) (SHA-256
`3d7965a279c32f33d4f4fe0ee7507f9b8c59c45010163da94c8cfc3cd88c85ec`)
preceded new responses. Its 4,693 hashes inherit the A02c receipt chain with
its explicit document transitions, plus A03 inputs. Only the two maintained
histories and the findings register change among these files at closeout;
[completion](../runs/a03/completion.json) binds both versions. No historical
manifest edits, retired native L restoration, integration, external data
access, scientific cache writes, tuning or production changes.

The target is potential temperature referenced to 0 dbar, averaged through
the geographically varying **fixed late-winter layer**, then expressed as
an anomaly. It is not SST. O01-T mapped Argo is a qualified comparison,
not independent truth or 22,052 independent replicates. ECCO also assimilates
overlapping observations. Retain the original H-volume observation operators,
ECCO depth intersections and Q3 clipped footprint convention (mapped value
uniform within footprint); subsequently average temperatures by **area**,
not volume. The observation month is the forcing month; the completed model
state carries the following boundary label, not a contemporaneous monthly mean.

* [Q3](v04q3_ecco_comparative_diagnosis.md): 48–56°N, 45–30°W, February
  2008–January 2013, 60 intervals, 120 matches including 30 clipped, also
  90 complete. Fit each product's calendar means over the same five years.
  B0 elapsed-time trapezoids include the prior boundary; only February 2008
  and February 2009 have dense half-day states (original dense versus two-point
  footprint RMS 0.00276 and 0.01581 K). The other 58 are two-point proxies.
  L endpoints here only on complete support.
* O02/B: same months, 22,052 common footprints, original supplied anomalies,
  temporal mean removed. L: same support January 2004–December 2018 and
  separately January 2008–December 2018. No observational extrapolation.
  Matched IDs, boundaries, selected labels, complete subset and L endpoints
  checked; B0 native reduction equals compact and original local variance
  rounds to 0.042920 K². Control uses its own authenticated trajectory.
* First gate stopped on comparing absolute Q3 Argo with supplied O02 anomalies.
  Corrected the **check**, not the data: exact absolute source match, then
  both paths agree after identical calendar removal within 10⁻¹² K.
  [Successful gate](../runs/a03/gate2/gates.json) reproduced Q3 local/regional
  variances for both supports and all cuts, and original L local/regional
  band powers and counts for both windows, all and three H groups, original
  and detrended (absolute tolerance 10⁻¹²). The standalone gate runner (12574f0c…) differs from the primary runner (fd4984c4…); only the latter source snapshot is retained. The primary reran the gates and produced byte-identical gate results. No changes
  to thresholds, masks, bands or endpoints after viewing responses.

## Accounting and alignment

At each scale let x be the time-centred group series, w fixed positive
wet areas normalized to one, r = Σwx and d = x − r. Population variances
are L = Σw Var(x), R = Var(r) = wᵀCov(x)w, D = Σw Var(d).
The cross term vanishes at each time: L = R + D. R/L measures shared
variance on **this** support, not pairwise correlation. D includes gradients
and basin differences as well as smaller structures; it is not eddy variance.
For reference minus simulation gaps Δ, report ΔR/ΔL and ΔD/ΔL signed,
not bounded or causal. Ratios with denominators ≤10⁻¹² in magnitude are
withheld. SD ratios are square roots of variance ratios, not skill.

For model M and reference O verify E = Σw Var(dM−dO) independently as
local centred RMSE² minus regional centred RMSE². Verify pooled covariance
C = (DM+DO−E)/2 against direct products. Pooled correlation = C/√(DM DO);
skill S = 1−E/DO against zero departures. Also compute weighted means of
cell temporal correlations and time means of weighted spatial pattern
correlations, not interchangeable with pooling. Monthly lag 1/12 correlations
use aligned segments. Primary spatial, error, nested and band identities
checked to absolute 10⁻¹⁰ K²; original L Parseval uses 2×10⁻¹² absolute and
relative. These are numerical checks, not measurement tolerances.

### Q3 reproduction and new departure comparison

K², original 120; final columns against Argo. Values rounded only here.

|Field|L|R|D|D ratio|Pooled r|S|
|---|---:|---:|---:|---:|---:|---:|
|Argo|.432469|.094125|.338343|1|1|1|
|B0 proxy|.094083|.075730|.018353|.0542|.069|−.022|
|Uniform two-point|.094068|.075720|.018347|.0542|.070|−.022|
|B0 endpoint|.101447|.081157|.020290|.0600|.052|−.034|
|B control endpoint|.293447|.269652|.023795|.0703|.097|−.019|
|ECCO mean|.161218|.110589|.050629|.1496|.135|−.045|
|ECCO endpoint|.168642|.116257|.052385|.1548|.121|−.060|

B0 proxy L/R/D ratios .21755/.80456/.05424 (SD .466/.897/.233);
gaps .338386/.018396/.319990 K². R/L is .805 versus Argo .218.
ECCO mean retains .373/1.175/.150 respectively (regional excess offsets
part of D gap: departure share 106.07%). Shallow/deep cuts give D ratios
.156/.144. With 90 cells B0 ratios are .234/.798/.051, departure share
93.54%, pooled r .055, S −.026; ECCO mean D ratio .124, S −.062.
Matched L0/control endpoints there retain .0587/.0607 of D, S −.034/−.015.

B0 proxy E = .345865 K² (.64675² − .26911² before rounding), C = .005416 K².
Ordinary cell r .373, departure cell r .101, mean pattern r .084 and
regional r .577 tell different stories. Matching departure SD requires
×4.294 and gives S = 2r−1 = −.863; the unconstrained least-squares factor
C/DM = .295 achieves at best r² = .0047 in sample. No scalar repairs the
pattern. ECCO E = .353644 K²; B0 proxy versus ECCO mean r .249, S −.063.
This is weak **conditional historical** agreement, not a requirement that
a stochastic realization reproduce observed phases.

### Sampling uncertainty and H1

Resample all products and locations together in February–January years.
Enumerate 3,125 one-year sequences and 125 circular two-year sequences
(truncate to five years), retaining multiplicities. Refit calendar means
within draw, or hold the original fit fixed; recompute centred departures,
gaps and skill. Five single-distinct-year refits have undefined ratios,
none excluded for two-year refits. No spectra of spliced samples.

|Support|ΔD/ΔL omitting successive years starting Feb 2008…2012|D retention range|R retention range|S range|
|---|---|---|---|---|
|120|.950, .930, .907, 1.006, .943|.0245–.0760|.487–1.021|−.0389…+.0011|
|90|.930, .916, .914, 1.003, .921|.0215–.0735|.532–1.009|−.0372…+.0027|

**H1 passes** (>½ every omission, both supports). Across refitted draws
the full share range is .698–1.633 and D retention .0071–.1379.
Refitted S ranges (full; central 95% descriptive interval):

|Cells / block years|Min…max|2.5…97.5%|Fixed 2.5…97.5%|
|---|---|---|---|
|120 / 1|−.097…+.024|−.079…+.014|−.064…+.005|
|120 / 2|−.089…+.011|−.057…+.003|−.056…−.0003|
|90 / 1|−.104…+.010|−.083…+.008|−.074…+.002|
|90 / 2|−.104…+.008|−.062…+.006|−.057…+.002|

Thus no convincing positive skill here, **not** reliable proof of negative
population skill. Full ranges, medians, exclusions, fixed and refitted
omissions: [120](../runs/a03/primary/Q120_draws.json), [90](../runs/a03/primary/Q90_draws.json).
Five years cannot bound observational error, dependence or selection effects.

## Spatial experiment

Within each mask, use angular bins anchored at (−180°,−90°), then repeat
at (−179°,−89°). Split each bin by four-neighbour connectivity through
shared positive native overlaps on the common edge. No seam wrapping,
diagonal links, paths outside the bin or region, or extra wet cutoff.
Seven fragmented native supports remain singleton footprints; no attempt
to unmix an already mapped value. The terminal mean is a statistic, not
one connected ocean cell. Check parent containment and that variance
removed equals weighted variance about parent series. This is not a
wavelength filter. [Graph](../runs/a03/primary/links.npz) and per-support
suffixes _0/_1.npz save graph inputs or labels, coordinates, areas and H.

Common area 1.91619×10¹⁴ m², 97.19% of selected nominal footprints
(minimum 4.67%); Kish area count 20,701, not temporal degrees of freedom.
H quartiles 88/118/161 m. Q120 8.901×10¹¹ m², 97.51% (minimum 87.30%),
H quartiles 167/196/219 m; Q90 6.848×10¹¹ m², 100%. One degree zonally
spans 20–105 km across support, 63–74 km in Q3, versus ~111 km meridionally.
Equivalent √area km (10th/median/90th percentile across groups):

|Scale|All groups|All km|Q120 groups|Q120 km|
|---|---:|---|---:|---|
|1°|22052|77/95/106|120|81/86/90|
|2°|5899|113/187/212|32|129/173/176|
|4°|1563|255/364/418|15|140/234/349|
|8°|458|241/682/828|6|165/309/564|

Local variance retention (group series first, then variance):

|Support|1°|2°|4°|8°|Mean|
|---|---:|---:|---:|---:|---:|
|Q120 proxy|.218|.281|.382|.591|.805|
|Q90 proxy|.234|.282|.397|.590|.798|
|B0 all|.237|.281|.375|.479|.583|
|L0 180|.249|.288|.366|.436|.075|
|L0 132|.243|.284|.365|.439|.099|
|L0 180 H≥150 m|.146|.168|.214|.268|.194|

The Q3 half-retention crossing at 8° survives shifting (.271/.396/.592
at 2/4/8°); all-cell L stays below half (.288/.367/.438 shifted).
Q120 S goes −.022/−.029/−.004/−.075; fewer groups need not improve
placement. L180 S improves .113/.135/.182/.240, cell r .391→.483;
B all S .063/.078/.113/.158. Terminal D skill is undefined, and B/L180
whole-domain r is **negative** (−.461/−.283). L180 R/L .007 versus Argo
.023 contradicts universal excess coherence.

On each region's own mean, L180 1° retention/S: North .296/.140, South
.205/.089, North Atlantic .236/.120, North Pacific .327/.192, South
Atlantic .123/.049, southern Indian .163/.016, supported interior
.236/.120, boundary adjacent .381/.031. H <50, 50–<150, ≥150 m yield
.391/−.075, .275/.124, .146/.097. Amplitude and agreement rank differently.
Gulf Stream, Extension, Kuroshio and Agulhas retain .192/.110/.107/.105
at 1°, .389/.231/.291/.290 at 8°, .506/.275/.486/.486 at their means;
1° S −.037/−.036/−.006/+.008. Weak frontal alignment generalises better
than the Q3 mean. Masks overlap; do not sum these results. The global D
includes between-region differences excluded by the own-mean comparisons.

## Joint scale and frequency result

Boxcar real FFT, equal nominal months, f = 12k/N cycles/year. Remove DC;
power |FFT|²/N² doubled except Nyquist. Slow 0<f<1/7, middle 1/7≤f≤1
(includes annual), fast 1<f≤6. Positive k ranges: 180 months 1–2/3–15/16–90;
132 months 1/2–11/12–66; 60 months **unsupported**/1–5/6–30. These
are unique frequencies before projection, not independent climate events.
Sum to time variance and verify local = regional + departure in every band.
Leakage and record length matter, especially for the one or two slow bins.

|180 months, 1° K²|>7 y|1–7 y|<1 y|
|---|---:|---:|---:|
|Argo|.04071|.06967|.09558|
|L0|.01324|.02902|.00897|
|L control|.03243|.03917|.00939|
|Argo deep|.03872|.05608|.09248|
|L0 deep|.00756|.01507|.00469|
|L control deep|.03967|.02305|.00450|

All-cell slow/middle/fast fractions of the L0 local gap: 17.8/26.3/56.0%.
Deep retains .195/.269/.051. Joint L180 local **deficit K² (retention)**:

|Scale|>7 y|1–7 y|<1 y|
|---|---:|---:|---:|
|1°|.02747 (.325)|.04065 (.417)|.08661 (.094)|
|2°|.02604 (.335)|.03381 (.459)|.06516 (.119)|
|4°|.02384 (.348)|.02357 (.542)|.03758 (.182)|
|8°|.02192 (.345)|.01575 (.619)|.02007 (.273)|
|Mean|.00380 (.013)|.00038 (.416)|.00022 (.134)|

The fast gap falls by .02145, .02758 and .01751 K² successively;
the largest step is **2°→4°**. In contrast the slow gap still retains
about 80% of its original size at 8°. Deep fast/slow retention there is
.142/.214. Q120 fast retention .079/.109/.161/.278/.434 likewise increases;
its 1° fast gap .24882 K² (73.5% of total) includes .22776 in departures
(only .0225 of fast D retained). The mean's middle-band ratio 1.047 partly
compensates its fast shortfall. Matching total power can conceal both
frequency errors and poor phase agreement.

January-start overlapping 120-month L blocks give 1° fast retention
.089–.106 (deep .046–.057); modern 132 months .090. L180 one-year
omissions give S .102–.119. Records also retain all contiguous January-start
96-month modern windows and first/last 48 months for Q/B; omissions are
non-spectral. These are sensitivity ranges, not additional independent samples.

### What changes with the anomaly operator?

On supplied anomalies, mean removal excludes DC only. Separate calendar
fits on identical complete years project out all integer cycles/year through
Nyquist; annual sine/cosine plus mean drops DC and 1/year only. Linear
detrending removes intercept and slope, affecting multiple bins. No interpolation
over fitted frequencies. L180 1° local/fast/slow retention:

|Filter|Local|Fast|Slow|
|---|---:|---:|---:|
|Original|.249|.094|.325|
|Calendar|.246|.091|.325|
|Annual harmonic|.247|.094|.325|
|Linear|.252|.093|.397|

Deep detrended slow retention rises .195→.265; modern slow moves .308→.255.
Do not infer a resolved long-period law. Q historical anomalies instead of
refitting give proxy D retention .0503/.0471 (120/90). Q raw mean-only,
linear and harmonic records include absolute seasonal Argo versus B anomalies:
operator diagnostics only, **not** matched anomaly adequacy scores.
Two-point averaging a sinusoid multiplies amplitude by |cos(πf/12)|,
zero at monthly Nyquist, unlike the continuous interval mean sinc(πf/12);
the two dense examples cannot determine the missing months.

For independent noise with Y observations per calendar month, subtracting
the fitted mean induces same-month correlation −1/(Y−1) by the covariance
of residuals. Seed 3103, 5,000 Gaussian series: mean lag-12 Pearson r
−.248/−.099/−.072 at 60/132/180 months (mean-only −.016/−.007/−.006).
Q3 calendar B proxy −.307 versus mean-only −.231; calendar ECCO mean
−.436 and Argo −.332. A negative lag alone does not establish physical
annual reversal; the white null is not a fitted model of ocean persistence.

### Removing represented transport

Control minus run, like-for-like endpoints, keeps atmospheric forcing,
anomalous Ekman heating, damping and diffusion. Q120 Δ(L,R,D) =
(+.192000055,+.188494806,+.003505250) K²: **98.17% regional**;
Q90 B 99.52%, L 99.66%. R/L rises .800→.919 for Q120 B endpoints,
regional variance reaches 2.865 times Argo, and 8° local retention
.637→1.986. Lag 1 rises .839→.956 while cell r falls .346→.310.
S improves slightly but stays below zero. This is not structural recovery.

On the entire support only .43% (B) and .58% (L180) of the increase is
the domain mean. L180 D increases .02958 K², including spatially broad
differences between regions. Local retention .249→.393 (8° .436→.699),
lag 1 .847→.905, cell r .391→.376, S .113→.048 (B .063→.005).
Deep slow power even exceeds Argo while fast power barely changes or
decreases. The control alters persistence and mainly slower power, not
just the amplitude of observed patterns. Neither comparison isolates all
ocean dynamics.

## Evidence and replay

Local generated evidence stays outside Git. [Scales](../runs/a03/publication/scales.csv)
and [bands](../runs/a03/publication/bands.csv) join by support, origin,
scale and pair. [Detailed ledgers](../runs/a03/primary/) use Q120/Q90 or
window_mask, then primary/shift → scale → fields/pairs/controls; triples
are local, regional, departure. They include fractions, signed shares,
losses from preceding level, correlations, area and depth distributions,
filter, block and omission results. See [Q120](../runs/a03/primary/Q120.json),
[all](../runs/a03/primary/180_Global.json), [deep](../runs/a03/primary/180_H_ge150.json)
and [sampling null](../runs/a03/primary/null.json). Undefined is not zero.

Inspected PNGs; accompanying PDF set (combined panels cover the twelve
topics): [support](../runs/a03/publication/support.pdf),
[preselected February maps](../runs/a03/publication/maps.pdf),
[components and skill](../runs/a03/publication/contrast.pdf),
[aggregation, region and H](../runs/a03/publication/scales.pdf),
[spectra](../runs/a03/publication/power.pdf),
[joint matrices](../runs/a03/publication/joint.pdf),
[controls](../runs/a03/publication/transport.pdf),
[sampling and filters](../runs/a03/publication/sampling.pdf),
[uncertainty](../runs/a03/publication/uncertainty.pdf),
[summary](../runs/a03/publication/summary.pdf). Final rendering expands
support limits and suppresses numerical zeros on log axes only.

Use a separate local reproduction tree at the above base with retained
inputs and original live documents, adding only A03 analysis files, not
overwriting any evidence. Python 3.11.6 project environment, assertions on,
one BLAS/OMP thread, Agg. With the frozen declaration copied into a fresh
runs/a03, run `python -B experiments/a03.py gate`, then the same command
with `primary`, then `python -B experiments/plot_a03.py publication`.
To declare independently use `freeze` before creating that directory
(the source inventory and free-space snapshot can differ). A changed
input fails closed; do not substitute today's histories or rewrite a seal.
[Runner](../experiments/a03.py), [calculations](../src/ssta_model/analysis/spatial_temporal.py),
[plots](../experiments/plot_a03.py), [tests](../tests/test_spatial_temporal.py).
Preflight ~195 GiB free; freeze 6.78 s, successful gate 18.63 s,
primary 263.16 s, peak RSS 1.40 GB, final render 11.96 s. About 23 MiB
retained. [Primary receipt](../runs/a03/primary/receipt.json);
[tests](../runs/a03/tests.log) 125 passed, one opt-in replay skipped.
No identity failures left unresolved.

## Decision and limits

For future V05, make departure variance primary alongside regional power,
coherence, nested losses, band fractions and absolute power, lag structure
after identical sampling, and spatial covariance by depth and regime. Use
historical pooled skill and pattern timing for conditional comparisons;
judge stochastic emulation by distributions and dependence, not calendar
phase matching. Preserve both origins, means and controls. For A04 measure
attenuation on the actual 1→2 and especially 2→4° supports, with 4→8°,
regional and slow-band controls; stratify deep and frontal cases, inspect
subannual loss and surviving slower gaps separately. The measured scales
are not prescribed wavelengths. No assignment to diffusion, forcing,
unresolved eddies or mapping error; no independent SST validation, error
budget, robust decadal inference or universal lack of skill. A06 benchmark
and other attribution questions remain open. No follow-on execution.

**A. Scale-dependent deficiencies established sufficiently to proceed to A04 using explicitly identified spatial and temporal diagnostic targets.**
