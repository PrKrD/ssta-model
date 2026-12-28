# A10 · Does the ECCO process comparison depend on the temperature zero?

28 December 2026 · F13 / H4 · **Outcome B — revise component attribution, not the state**

A 10 K change of origin reverses the sign of the original regional horizontal
advection work. Pairing heat and volume removes that dependence. It also
reverses the ordering of horizontal work against B0 on both scales. The
large horizontal and vertical changes mostly cancel: paired local net
ocean work is **+.002753 instead of +.002725 K² per interval**. The strong
surface RMS contrast survives. Evidence for a missing source or excessive
sink still fails the original correction tests.

This is a prospective qualification of the component tables in
[Q2b](v04q2b_ecco_reconstruction.md) and [Q3](v04q3_ecco_comparative_diagnosis.md).
Their heat accounts in the original convention, reconstructed temperatures
and state comparisons stand. It is not a correction to ECCO data.

## Evidence, controls and reproducibility gate

Clean main and live origin/main matched A09
`222593e66d49a7e7bc4ca6fe67f8c67279bb8bb9`, [receipt](../runs/a09/completion.json)
SHA-256 `0e7c9cddbd5726a2519c43ab2dfca6c6392b62f536ac36f29aea7b981ec88c2f`.
The original independent audit (SHA-256
`4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde`),
F13, H4 and Appendix 3 motivate the shift and February test. The
[declaration](../runs/a10/declaration.json), SHA-256
`328c734fd384a6e502107b05e1cc6e20c4a22fe2338969d8649829ee59182e8e`,
froze the [design](../configs/a10.toml), free space (205.44 GB) and
21,092 identities before new comparisons. A09's exact document transitions
were applied to its predecessor list, never to historical manifests.
Q2b output seal `91894a3c7911552da9b174265faaf69318e975f0561a42436d08e770118815c4`;
Q3 receipt `a578c27beb24b6d8cfe078ecfac851b0d33d990ca6d962e44bbbafacb40ac202`.
Both Q2a receipt object lists agree; 363 retained raw identities verified.
No new data, restoration, retired repositories or integration.

Before testing alternatives, reproduced all three original native primary
statistics, static operators, states, heat and temperature maps, six Q3
support/cut process tables, equal fit, five omissions and both full and
complete block tables including correction margins. See [gate](../runs/a10/baseline3.log).
The first validation script demanded bitwise equality of a matrix product
differing by 1.78e−15 K; use 2e−15 relative, zero absolute for those state
products. The second compared a statistics dictionary with the enriched
one including separate support metadata; the operator checks handle geometry.
An initial face probe propagated NaNs through zero-weight dry levels; using
Q2b's wet quadrature restored exact original face convergence. These were
checker issues; no historical gate or product changed.

P established feasibility, Q1 specified this experiment, Q2a supplied the
inputs. The fixed-layer notes, V01 and V02-R define a different, fixed-volume
budget. A01/A01b case and cache protections remain unchanged. The accepted
checkout is not the historical operator: B0 uses its saved original geometry
and tendencies. A03's spatial deficit and sampling caveats, A04b's distinction
between resolved work and numerical loss, A06's shared observational information,
A07's forcing dependence, A08's sampling mismatch and A09's zero-donor limit
remain in force. Archived L histories and independent freshwater diagnostics
are not needed or inferred.

## 1–4 · Conservation, reference and physical assignment

[Native accounting and errors](../runs/a10/figures/native.pdf) ·
[closure](../runs/a10/closure.json) · [error ledger](../runs/a10/errors.json)

ECCO V4r4 native LLC90, 195 wet centres in 48–56°N, 45–30°W, area
889.753×10⁹ m². Original fixed winter H (82.41–513.96 m) comes from 16×16
spherical quadrature with full E3 support. For layer k with positive-down
reference interfaces, d=drF hFacC; f is clipped (H−upper)/drF, or the
indicator lower≤H (shallow) or upper<H (deep). Cuts are above the seabed;
no geothermal or bottom-absorption addition. Each of 61 boundaries uses

    s = 1 + ETAN/Depth,  h = Σ f d s,  C = R Σ f d s THETA,  T = C/(R h).

R=1029×3994 J m⁻³ K⁻¹ for ECCO, **not** B0's 1025×3990. C is J/m²,
h metres. Fixed reference fractions move with the vertical coordinate.
The endpoint-only alternatives (H+ETAN)/s for datum −H and H/s below
the surface are not flux budgets. Mean THETA uses reference wet thickness.

Convergence positive inward: west−east+south−north, upward lower−upper.
ADV and DF are already face-integrated. UVELMASS and VVELMASS take dyG drF
and dxG drF once; WVELMASS is already per area. Do not apply a second
wet factor. Re-read signed ADV and volume faces for all 60 months. Tile 10
north at j=89 joins tile 2 west at (89−i,0); all 13 pairs agree level by
level, entering with opposite signs. Shared min(f₁,f₂) cancels; the deeper
side retains its excess step. Rechecked external, step and shared sums,
including shifted advection. This verifies the selected seam, not a global
independent LLC topology.

For interval seconds τ, Q in W/m², q=Q/R in K m/s and v in m/s,
ΔC/τ−ΣQ and Δh/τ−Σv are measured independently **before** including them.
Original worst monthly area RMS, heat / volume:

|Cut|W/m²|m/s|
|---|---:|---:|
|Fractional|7.52360e−5|3.09287e−12|
|Shallow|7.37278e−5|2.96502e−12|
|Deep|7.73940e−5|3.37210e−12|
|Strict limits|.001|1e−10|

These are not roundoff in the subsequent identity. With arithmetic midpoint
subscript m, expanding the endpoint products cancels both cross terms:

    Δ(hT) = h_m ΔT + T_m Δh = τ Σ q_i,     Δh = τ Σ v_i.
    J_raw,i = τ Q_i/(R h_m),     J_move = −T_m Δh/h_m.
    J_pair,i = τ (Q_i/R − T_m v_i)/h_m,    Σ J_pair,i = ΔT.

Use R once. The assigned corrections sum to J_move; adding it again is
wrong. Heat and volume retain their own storage and residual ledgers.
An increment in K is not an original physical heat flux.

|Paired temperature component|Heat convergence in original units|Volume convergence|
|---|---|---|
|Lateral ADV|Horizontal including exterior and exposed steps|Lateral including same faces|
|Lower ADV|Stored vertical ADV **minus** signed top ADV|Stored vertical volume **minus** signed top volume|
|Surface|TFLUX − oceQsw + absorbed shortwave + signed top ADV|Signed top −WVELMASS at surface|
|Lateral, explicit vertical, implicit vertical DF|Each original diffusive convergence|Zero for each|
|Remainder|Independent heat residual|Independent volume residual|

The archived vertical heat and volume both **include** top; the named
lower heat already excludes it. The top ADV diagnostic is tiny (native
maximum absolute 3.26e−9 W/m²); the volume is not zero. TFLUX metadata
includes mass heat. Deposit shortwave by differences of
.62 exp(−z/.6)+.38 exp(−z/20), z in metres, zero from the first centre
below 200 m, applying f. No second freshwater heating, shortwave or volume.
The files do not supply oceFWflx. Only the combined surface mass convention
is identifiable. For the historical split book the top reference change
in mass-inclusive nonshortwave deposition, holding its archived ADV-top
diagnostic fixed; do not infer a temperature of freshwater. Equivalently
shift combined surface-plus-top once. Pure radiation and diffusion do not shift.

At c=0 and 10 K transform boundary C*=C−Rch, T*=T−c, and signed
mass transports Q*=Q−Rcv before convergence, fitting and mapping. Recompute
residuals from transformed storage and transports: Q_res*=Q_res−Rcv_res.
Thus ΔT*=ΔT, T_m*=T_m−c. Raw changes −τcv_i/h_m cancel +cΔh/h_m
from motion; paired changes cancel **within each term**. This is a coordinate
change, not cooling or an offset to fitted anomalies.

Maximum paired physical difference **3.770e−15 K**, RMS 7.390e−16 for
that term (fractional residual, November 2011, cell 1, tile 2 j45 i1).
Maximum scaled discrepancy the same; scale max(1 ledger unit, absolute
operand scale) prevents unstable division near cancellation. Worst paired
total closure 4.441e−15 K (RMS 1.071e−15; shallow July 2010, tile 10 j85
i44), shifted raw closure 4.552e−15. Residual transformation error ≤2.081e−12
W/m², scaled ≤4.894e−15. Maximum duration-fit native component discrepancy
3.459e−15 K. The mapped comparisons and refits agree to ≤7.772e−15 scaled,
well inside 10⁻¹⁰. No conservation, unit or timing defect.

## 5–6 · Why the separate correction is misleading

[Partition figure](../runs/a10/figures/partition.pdf) ·
[RMS of actual differences](../runs/a10/sensitivity.csv) ·
[component estimates](../runs/a10/components.csv)

Use February 2008–January 2013 forcing labels, actual UTC month starts,
28–31 days including both leap Februaries. Fit completed endpoints by
calendar phase on selected years. Subtract the previous cyclic phase at
the actual start, including initialization. Subtract from each J the
phase sum of J divided by phase seconds times actual seconds (alternative:
mean increment). Append the sum of fitted increments minus the cyclic
endpoint-climatology change. This preserves Δx exactly for anomaly x.
Motion is absent after pairing. Because fixed linear maps commute with
these fits, verify native and mapped closure; pairing itself does not
commute with mapping.

Keep 120 joint static footprints (890.096×10⁹ m²), including 30 clipped
at the north/south edges with the original Argo value uniform over the
retained part. Repeat on 90 complete (684.837×10⁹ m²). Spherical overlap,
native B child H-volume and cut-specific ECCO reference volumes normalize
temperature within each footprint. Heat uses area maps, B heat at native
parent depth. Never infer one ledger from the other. Common wet areas
weight local moments or regional series **before** work. Native Q2b instead
uses native area locally and reference volume regionally. Its fractional
local/regional endpoint variances .171836/.102968 K² and paired ocean work
+.002895/−.001395 K² are not the matched estimates.

|Fractional RMS change, K/interval|Native shift, physical|Native shift, fitted|Q120 shift, fitted|Q120 pairing minus original, fitted|
|---|---:|---:|---:|---:|
|Lateral|.36953|.29851|.28530|.27222|
|Vertical → lower|.36919|.29797|.28475|.27176|
|Surface|.003186|.001736|.001705|.001607|
|Motion|.000503|.000435|.000433|.000362|
|Residual|3.27e−7|1.48e−7|1.03e−7|1.08e−7|
|Ocean|.003178|.001752|.001722|.001608|
|Total|6.61e−16|5.91e−16|4.25e−16|5.85e−17|

The small motion term measures the **sum**, not the individual corrections.
Variable volume divided by thickness retains interannual fluctuations after
calendar fitting. As a counterexample, separately volume-mapping T_m, v
and h_m before forming the product changes the fitted lateral correction
by .00424 K RMS. Native pairing is authoritative.

|Q120 signed work K²/interval|Original|Gross at 10 K shift|Paired, either origin|B0 comparator|
|---|---:|---:|---:|---:|
|Local lateral|−.002348|−.010844|−.012579|−.003870|
|Local vertical/lower|+.013284|+.021774|+.023543|−.01012|
|Regional lateral|−.010954|+.001395|−.000566|−.005365|
|Regional vertical/lower|+.013872|+.001564|+.003544|−.008218|

Local vertical RMS .24109 → .27214 K; regional lateral .15031 → .08985,
vertical .11122 → .05389. Both horizontal work rankings against B0 reverse.
These exceed the frozen flags (sign change, ≥10% RMS or ≥.001 K² work,
about a tenth of Q3's positive-work contrast). The flags describe effect
size, not statistical acceptance. Neither ordering identifies a causal sink.
Unchanged local lateral/explicit vertical/implicit vertical/net vertical
diffusion RMS .04581/.13183/.11498/.04697 K; work −.00549/−.01239/
+.00967/−.00272 K². Subtotals overlap. Gross W/m² still belongs to the
original convention.

## 7–10 · Which ocean and surface findings survive?

[Work figure](../runs/a10/figures/work.pdf) · [all points and omissions](../runs/a10/points.csv)

B0 uses the original annual24 atmospheric heating plus explicit damping as
surface. Ocean includes horizontal advection, paired vertical exchange,
horizontal diffusion and anomalous Ekman heating exactly once. Numerical
residual and calendar remain separate. ECCO ocean is advection plus all
diffusion. ECCO includes variable circulation, mass heat and radiation:
its lower boundary is not B0 exchange, nor its surface independent noise.

Sum increments within group **before** splitting signs. For each additive
increment J and intact anomaly pair, W=x_mid J=x_start J+J²/2+
J(Δx−J)/2. Sum W to Δ(x²/2); sum the centred increment covariance matrix
to Var(Δx). Average positive and negative parts over **all** intervals and
areas, including zeros. Mean absolute work is positive minus negative.
Divide work by mean days × x_mid² (mean of the product); start slope uses
centred start covariance divided by mean days × centred start². None is a
feedback coefficient. Exposure ≤1e−18 is undefined; no such draws occurred.

|Ocean|RMS K|Positive / negative K²|Net K²|Net / negative day⁻¹|Start slope day⁻¹|
|---|---:|---|---:|---|---:|
|Local original|.123004|.018067 / −.015342|+.002725|+.000572 / −.003219|−.001487|
|Local shifted gross|.122638|.018009 / −.015290|+.002719|+.000570 / −.003208|−.001493|
|Local paired|.122647|.018028 / −.015275|+.002753|+.000578 / −.003205|−.001486|
|Local B0|.110669|.007603 / −.013467|−.005864|−.002051 / −.004711|−.004496|
|Regional original|.076176|.008599 / −.010516|−.001917|−.000584 / −.003205|−.002273|
|Regional shifted gross|.076014|.008586 / −.010460|−.001875|−.000571 / −.003188|−.002266|
|Regional paired|.076008|.008597 / −.010454|−.001856|−.000566 / −.003186|−.002259|
|Regional B0|.079481|.004407 / −.010356|−.005948|−.002587 / −.004504|−.004503|

**Yes at the primary point**, ECCO net local ocean work stays positive
(change +.00002814 K²); **no robust positive sign**: refitted one-/two-year
ranges [−.00214,+.00850] / [−.00146,+.00660]. Paired start covariance
−.007590 plus self .007521 and cross .002822 explains the positive
midpoint result here. B0 starts at −.013802. Paired positive work exceeds
B0 locally, as does the positive rate .003782 vs .002660/day, but the
rate difference spans zero. B0 removal is stronger **per exposure**, not
in absolute negative work. ECCO local ocean work varies from −.00450 in
JJA to +.01424 in SON; these five-season estimates are descriptive.

|Surface|RMS K|Positive / negative K²|Net K²|Cov(surface,ocean) K²|
|---|---:|---|---:|---:|
|Local original|.148951|.018202 / −.021085|−.002883|+.005543|
|Local paired|.148318|.018102 / −.021021|−.002919|+.005661|
|Local B0|.099195|.012162 / −.006233|+.005929|+.003629|
|Regional original|.126236|.015432 / −.013809|+.001624|+.006395|
|Regional paired|.125841|.015340 / −.013784|+.001556|+.006441|
|Regional B0|.088355|.011139 / −.005214|+.005925|+.003894|

Surface RMS remains larger, not necessarily more reinforcing. Strong
**within-ocean** compensation persists (local horizontal–vertical ADV
covariance −.06135 → −.06806 K²). Surface–ocean increments instead covary
positively: twice covariance / Δx variance .229 → .234 locally, .372 →
.374 regionally; B0 .247/.355. Local increment variance .048436 ECCO vs
.029382 B0 K². Positive common-wind covariance in B0 is not an independent
ocean source. The local covariance difference still spans zero in one-year
blocks; a regional positive difference does not identify a causal interaction.

## 11 · What does the first phase contribute?

[Correction figure](../runs/a10/figures/bounds.pdf) ·
[intervals](../runs/a10/corrections.csv) · [draws](../runs/a10/draws.csv) ·
[ranges](../runs/a10/ranges.csv) · [full sensitivity envelope](../runs/a10/robustness.csv)

The conservative bound sums absolute midpoint work **by correction**, then
averages. Original ECCO: heat residual, motion and calendar. Paired:
paired residual and calendar only. B0: numerical and calendar. Assigned
volume work is not unexplained error. For positive work and signed negative
rate test ECCO minus B0 minus **both** bounds, each normalized by its own
exposure where appropriate. No correction is actually given to the ocean.

|Local K² per interval|Signed correction|Bound|Feb 2008 contribution|All five Februaries|Remaining 55|
|---|---:|---:|---:|---:|---:|
|Original|+.00001887|.00118445|.00015699|.00110090|.00008356|
|Paired|+.00002683|.00109470|.00015548|.00109467|3.17e−8|
|B0|−.00004235|.00045259|.00007124|.00045259|<2e−15|

All entries use the full denominator 60. February 2008 alone accounts for
14.20% of the paired bound, **all Februaries 99.997%**. Individual paired
February absolute sums before division by 60 are .009329, .011850,
.006654, .028319 and .009529 K² respectively. Regional paired bound
.00040833 (February 2008 .00002423; non-February 1.48e−9), original
.00048176, B0 .00006652. The first interval is not discarded.

With equal increment fits each internal phase has matching prior and
completed samples. The February calendar increment equals the mean across
selected years of end minus start, i.e. (final−initial)/5 for intact years.
Verified this identity for every multiset. Repeated isolated years break
telescoping; leap-day durations additionally affect the primary fit. The
first phase recurs even when year zero is absent. The upper one-year
paired bound reaches .04440 K² at the 97.5th percentile (.02607 two-year).

Refit every selected completed reference and all process means using the
same five February years for both systems. Preserve each original start/end
pair, never a transition across artificial joins. Enumerate 3,125 ordered
one-year draws and 125 circular two-year triples truncated to five years;
126 and 51 distinct multisets respectively, with exact multiplicities.
Central 95% ranges are descriptive, not coverage-calibrated. No draws
removed. The primary comparison and both shifts cover all three cuts,
both supports, both fits and five year omissions. No tuning to a best case.

|Local paired contrast|One-year range|Two-year range|
|---|---|---|
|Ocean RMS K|−.00866 to .03014|−.00901 to .03005|
|Surface RMS K|.02780 to .05274|.02192 to .05274|
|Positive ocean K²|.00326 to .01171|.00310 to .01166|
|After bounds|−.05671 to .00888|−.03498 to .00888|
|Negative rate day⁻¹|.000815 to .003738|.000815 to .003785|
|After bounds|−.02737 to .00112|−.01321 to .00112|

Original positive-work margins [−.05671,.00883] / [−.03511,.00883];
negative-rate [−.02739,.00109] / [−.01321,.00109]. Pairing does not
resolve them. Holding the full calendar fits fixed **instead**, exploratory
local positive margins [.00547,.01256] / [.00621,.01154] and negative-rate
margins [.000817,.001982] / [.000800,.001885] exclude zero. This removes
fit uncertainty and is not the acceptance test. Regional paired positive
difference [−.000152,.005488] / [.000831,.004791] even before bounds.
Across all refitted cut/support/fit block ranges, the lowest surface RMS
contrast remains +.01446 K locally and +.00867 regionally; across points
and omissions minimum +.03000 and +.02004. Magnitude is not work.

## 12–15 · Decision and dissertation language

* **H1 unchanged, suggestive locally.** Greater positive work does not
  survive the ambiguity test, and regional support is weaker.
* **H2 unchanged, relative only.** Greater normalized B0 removal is not
  greater absolute loss. No causal damping estimate survives.
* **H3 unchanged, descriptive.** Positive evidence is the surface RMS
  contrast, offsetting ocean components and the spatial-scale discrepancy,
  not merely rejection of H1/H2.

The state comparison is unchanged. Matched local / regional / spatial
departure variance (K²) remains Argo .432469/.094125/.338343, B0 proxy
.094083/.075730/.018353, ECCO mean .161218/.110589/.050629. Thus B0
retains only 5.42% of observed spatial contrast despite 80.5% regional
variance. Endpoint local values .101447 and .168642 differ from means.
Only two B0 months have dense histories; the other 58 use two endpoints.
The local deficit is robust, the regional one uncertain. ECCO and Argo
share observations; fitted five-year lag statistics cannot identify memory.

**Outcome B** because component-level process comparisons materially change,
even though the grouped hypotheses do not. In the dissertation, label Q3's
original component numbers *gross heat convergence divided by midpoint
heat capacity in the retained reference*. Use paired numbers for invariant
temperature attribution. Report local versus regional signs, bounds and
support together. Do not equate these partitions with unique mechanisms,
independent truth, submonthly covariance, recoverable variance, freshwater
temperature or an atmospheric noise prescription. No additional ECCO
investigation is needed for this qualification.

Recommend only A11/F14, the inference limits of short, repeatedly fitted
historical comparisons. No subsequent work authorized or started. Historical
γ=16.072239642825945 W m⁻² K⁻¹ through V04-R after the audits; 16 only
for future deferred V05. Nothing in production changed.

## Reproduction and retained evidence

Use an isolated reproduction directory with the original project environment,
A09 source and local evidence, plus new A10 files; never overwrite a seal.
Original freeze: `python -Bu experiments/a10.py`. For replay instead put
the original declaration in a fresh runs/a10 (free space is host-specific).
From the repository root in zsh:

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/a10mpl
py=.venv/bin/python
$py -Bu experiments/baseline_a10.py
$py -Bu experiments/native_a10.py bench
$py -Bu experiments/native_a10.py all
$py -Bu experiments/compare_a10.py bench
$py -Bu experiments/compare_a10.py all
$py -Bu experiments/assess_a10.py
$py -Bu experiments/check_a10.py
$py -Bu experiments/plot_a10.py
export SSTA_A02B_HISTORY=1 SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1 SSTA_A05B_HISTORY=1 SSTA_A05C_HISTORY=1 SSTA_A06_HISTORY=1 SSTA_A07_HISTORY=1 SSTA_A08_HISTORY=1 SSTA_A09_HISTORY=1 SSTA_A10_HISTORY=1; /usr/bin/time -l .venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_ecco*.py tests/test_{donor_work,argo_fixed_layer,argo_thermodynamics,paired_exchange,prescribed_subsurface,subsurface_anomaly,subsurface_memory,vertical_exchange_adequacy,transport_sampling,feedback_identification,surface_feedback,effective_surface_exchange,expanded_annual_forcing,expanded_forcing,forcing_characterization,forcing_representation,atmosphere_skill,pressure_ridge,constrained_pressure,unreconstructed_forcing,radiative_forcing,fixed_layer_baseline,fixed_layer_depth_audit,reference_integrity,wet_faces,connectivity_response,observation_uncertainty,observed_heat_budget,spatial_temporal,long_reference_analysis,transport_representativeness}.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

Per-cut NPZ suffix 0/10 denotes c. Heat W/m² uses Q2b order, volume m/s
aligned to those slots (top mass in slot 5 zero-based), content J/m²,
assigned/paired/raw K, raw last slot motion. Paired slots 1 and 5 are
lower and nonshortwave-plus-top. Distribution NPZ stores additive covariance
matrices, time-mean work maps and spatially averaged interval work by
cut/support/fit/scale/case. Draw calendar NPZ columns: five zero-based years,
two multiplicities, B0 and regional flags, then signed and absolute work
contributions (each 60×2, residual then calendar; repetitions included).
Draw CSV unprefixed metrics are differences, E/B prefixes individual systems.
Fixed fits are secondary; false equal means duration. Figures include
inspected previews, PNG and vector PDF.

Measured by /usr/bin/time -l: baseline 7.31 s; two-month face probe 5.21 s,
full stream 68.06 s; six-multiset probe 2.25 s, matrix 42.79 s. Peak analysis
RSS 751 MB, [327 tests](../runs/a10/regression.log) 1.29 GB, one Starlette
deprecation warning. About 60 MiB retained, below 1 GB. [Style checks](../runs/a10/finalstyle.log)
pass. [Decision](../runs/a10/decision.json) and generated diagnostics stay
local. Publication only: [seal script](../experiments/seal_a10.py) verify
after live updates, seal after staging, complete after push. [Integrity](../runs/a10/integrity.json)
binds outputs, sizes, sources and exact live-document hash transitions;
[completion](../runs/a10/completion.json) binds it to the verified publication.
