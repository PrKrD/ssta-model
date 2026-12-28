# A06 — How much of the variability gap could be observational?

28 December 2026 · F03 · historical offline comparison

**Outcome A.** The historical ocean model has too little local, spatial
departure and fast variance **relative to the mapped fixed-layer target**.
It also places the small contrasts poorly. Neither the vertical discretization
tests nor matching the calendar or restricting the Atlantic comparison to
complete footprints removes these results. The stronger North Atlantic mean
is real in this sample but less stable. None of these tests partitions the
gap between model error and uncertainty about the actual ocean.

## Frozen comparison and evidence

Clean local and remote main started at A05c
`273774979d5533de783429fa36158d6152935905`, not the historical operator that
generated B0 and L0. [Declaration](../runs/a06/declaration.json), SHA-256
`f5aaa8dccba1627cbbda024e6493fc3071cbe4a2327f55950d362ff9c9eb23f9`,
binds the [plan](../configs/a06.toml) and 7,241 verified inputs, carrying
forward the [A05c receipt](../runs/a05c/completion.json) and its explicit
live-file transitions. [A01](a01_historical_result_identity.md) and
[A01b](a01b_case_selection_cache_correction.md) establish case identity;
selection and cache safeguards stand. No corrected A02 trajectory substitution,
restoration of retired L fields, new integrations, outside data acquisition,
geometry, observation, tuning or atmospheric regression changes.

[Baseline](../runs/a06/baseline.json): reran [A03](a03_spatial_temporal_variability.md)
identity, compact/native, endpoint, Q cut and spectral gates before sensitivity.
Checked O01/O01-T common masks and H/area arrays, source dates, wrapped
coordinates, vertical results and calendar anomalies. Compared both origins'
archived primary field variances at all scales to 10⁻¹² K² absolute and
band powers to 2×10⁻¹² absolute/relative where archived. No revised tolerances.
Population variances in K² below; percentages always **variance**, not SD.

|Comparison|Months × cells|Argo local / mean / departure|Model local / mean / departure|Local retained|Fast retained|
|---|---:|---|---|---:|---:|
|B0 endpoint|60 × 22,052|.18119 / .00103 / .18016|.04292 / .00060 / .04232|23.69%|9.49%|
|L0 endpoint|180 × 22,052|.20596 / .00477 / .20119|.05124 / .00036 / .05088|24.88%|9.39%|
|L0 modern|132 × 22,052|.22597 / .0045 / .2214|.05493 / .0005 / .0545|24.31%|9.03%|
|Q120 B mean proxy|60 × 120|.43247 / .09413 / .33834|.09408 / .07573 / .01835|21.75%|7.92%|
|Q90 B mean proxy|60 × 90|.4447 / .1091 / .3356|.1041 / .0871 / .0171|23.42%|8.52%|

## What is actually observed?

[Scripps Institution of Oceanography, UC San Diego, Roemmich–Gilson Argo
Climatology 2019](https://sio-argo.ucsd.edu/RG_Climatology.html), historical
Argo-only analyses January 2004–December 2018 (provider update 17 January
2020). Credit International Argo and national programmes, [Argo GDAC](https://doi.org/10.17882/42182);
Roemmich & Gilson (2009), Progress in Oceanography 82, 81–100.
The two NETCDF3_CLASSIC files in data/raw, each 2,216,207,772 bytes, lack
global version attributes. Release inferred from names, metadata and record,
not from an internal revision. Exact identities:

* RG_ArgoClim_Temperature_2019.nc — `89e75f8e891cfca338e55b39633a6213071ff6be910caba62983e31e4af34481`
* RG_ArgoClim_Salinity_2019.nc — `6189df73dfe6a39b6bd523ba361ebde2fd97f718381204738dc6009f44f3eaf4`

145 × 360 one-degree centres, −64.5…79.5°N, 20.5…379.5°E sorted to
−179.5…179.5°, 58 pressures 2.5…1975 dbar. TIME 0.5…179.5 months from
2004-01-01 identifies months, **not** known instantaneous samples, uniform
calendar integrals or an exact temporal kernel. No extensions or enhanced
33-profile fields. [Provider methods and caveats](https://sio-argo.ucsd.edu/RG_Climatology.html):
monthly weighted least squares using the nearest 100 profiles for the mean,
optimal estimation, changed equatorial zonal correlation scaling (8 vs 4;
not an extratropical length). The mean/annual cycle guide estimation;
early sparse sampling can pull estimates toward a warm background. The
global array grew from about 1,000 in 2004 to over 3,000 by late 2007.
Broad profile neighbourhoods can mute fronts. None of this specifies a
cell's effective degrees of freedom, local resolution or anomaly weights.

Only static means and monthly anomalies of T and SP, coordinates and masks.
Bathymetry 0/1 and mapping pressure limits 675/975/1025/1175/2000 (−9
missing) are neither profile QC nor errors. No profile histories, local
counts/densities, QC decisions, observation windows, kernels, background
variance, normalized error, posterior/analysis uncertainty, SD, SE, MSE or
cross-covariances. No defensible high/low-error or float-density split.
Finite coverage does not demonstrate accurate sampling. [O01-T](o01t_argo_potential_temperature.md)
flags June 2007 at 79.5°N, 3.5°W, 2.5 dbar: 1.05856 K below calculated
freezing. Preserved, not recoded as missing or extrapolated as an error SD.

### From the ocean to a matched quantity

The ideal column quantity is the integral of potential temperature from
0 to local H divided by H, averaged over the desired time and wet volume.
Here profiles are already statistically mapped, not raw casts. The exact
downstream operator is known; mapping, nonlinear conversion and integration
need not commute. See [O01](o01_argo_fixed_layer_observations.md).

1. Decode float32 −999 as missing. Add each ARGO_TEMPERATURE and
   ARGO_SALINITY MEAN to its ANOMALY before conversion. Treat ITS-90 °C
   as in situ (qualified by O01-T, not explicitly certified), SP as PSS-78.
   Use GSW SA_from_SP with p, longitude and latitude, then pt0_from_t
   at 0 dbar; reject negative SP, invalid or nonfinite required values.
   Depth in m positive down is −z_from_p(p, latitude). Differences in K.
2. Keep V02-R fixed late-winter geometry: de Boyer Montégut v2023,
   density increment .03 kg m⁻³ from 10 m; maximize valid monthly MLD on
   source grid first, then valid-ocean bilinear transfer. Use each active
   native overlap area A and its H, not a single representative depth.
   Assume the mapped profile uniform horizontally inside its footprint.
   Hold first value to surface; integrate linear segments exactly. For
   thickness d into interval Δ, weights d−d²/(2Δ), d²/(2Δ). Trapezoids
   with interpolated endpoint are the same method. No bridging, bottom
   extrapolation, or missing-volume renormalization. Require every positive
   coefficient valid for every overlap in all 180 months.
3. Sum A times integrals divided by ΣAH. Map model computational parent
   values through native wet volumes onto the same footprints. Effective
   H = ΣAH/ΣA is descriptive. Score with wet **area** thereafter.
   Common area 191.619 million km² (83.97% active; N 73.33%, S 90.73%),
   including 6.348 million km² active fringe. All 3,969,360 samples fixed;
   no changing vertical eligibility to compare. Streamed 342,519 required
   level-cell values/month (3–49 per cell), reproducing O01 reference-relative
   T and O01-T absolute θ to 10⁻¹² K. No change of support.
4. Subtract own 15-year calendar climatology from integrated θ. O02 B:
   Feb 2008–Jan 2013 forcing months versus completed states labelled at
   the next boundary. L: Jan 2004–Dec 2018, also Jan 2008–Dec 2018;
   use supplied anomalies and centre each window. No inference from
   unavailable native L states. [Q3](v04q3_ecco_comparative_diagnosis.md)
   instead fits five common February–January years separately per field,
   48–56°N, 45–30°W. Clip full-E3 matches to 195 ECCO columns, use native
   B volumes and ECCO cut-specific volumes then same matched area. Keep
   Argo uniform over clipped part; Q90 removes 30 partial footprints,
   retaining 76.94% of matched area. L cannot be recut.

## Tests of representation

**Vertical.** In one test replace only the constant surface cap by the
second sample where already required. Separately reconstruct odd interior
levels linearly from retained neighbours, preserving the deepest required
point and original H (thus changing interpolation near some boundaries).
No artificial deeper data. B absolute/anomaly RMS changes .00389/.00139 K
and .01684/.01080 K; L anomaly .00143/.01080 K. B Argo local, departure,
1–4° variances become .18133/.18030/.07228 and .18040/.17938/.07188 K².
Coarsening RMS .00955/.00939/.01138/.01256 K for DJF/MAM/JJA/SON
(calendar seasons, not common winters). By increasing H class .02139,
.01167, .00498 K; stronger vs weaker shallow stratification .02775 vs
.01287 K (median split within class on full-record mean absolute surface
minus layer θ, not buoyancy frequency). Source-T convention sensitivity
.000247 K B anomaly RMS; O01-T maximum anomaly change .00649 K. Neither
estimates actual T/SP uncertainty.

[Reuse V04-M](v04m_fixed_layer_depth_audit.md): containing versus bilinear
native H RMS 11.43/8.84 m N/S, effective relative RMS 2.23%; six prescribed
southern examples .000361–.012888 K deseasonalized differences. Not a global
bound on MLD sampling, criterion, epoch or within-cell covariance.

**Space.** With normalized wet weights and centred cells, local variance
equals variance of the weighted mean plus weighted variance of departures.
Connected wet components inside nested tiles use A03 origins (−180,−90)
and (+1,+1) shift. No seam shortcut. Residual energy equals fine minus
coarse energy by orthogonal projection, also for cross-products and bands.
Instantaneous spatial variance before removing cell time means is distinct:
B Argo/model .20406/.05804 K² versus centred departures .18016/.04232.
Across 1°, 2°, 4°, 8°, mean, B retains 23.7/28.1/37.5/47.9/58.3%;
L 24.9/28.8/36.6/43.6/**7.5**%; Q120 21.8/28.1/38.2/59.1/80.5%.
The Atlantic mean advantage does not generalize to the whole domain.
B 1–2°, 2–4°, 1–4° contrasts retain 1.77/3.52/2.78%;
shifted 1–4° 2.84% (L 3.13→3.17%; Q120 2.61→2.47%).

Mean endpoint-area weighted eastward squared increments at 1/2/4 connected
steps (84/167/334 km) are .0522/.1429/.2213 K² Argo vs .000565/.00182/.00502
B. At one step east/north (21,652/21,256 pairs), RMS per 100 km
.271/.255 vs .028/.037 K; neighbouring temporal correlations .898/.839
vs .994/.981. Distance uses parallel arc or meridian. These describe
fields, **not** mapping-error lengths. Common averaging approximates scale
loss, not the unknown RG filter. In O=S(T)+ε, smoothing can remove genuine
variance, while moving eddies sampled unevenly can create apparent contrasts.
No deconvolution or correction from nominal spacing.

|Support|Cells|B local %|L local %|B 1–4° %|B fast %|B required local K|
|---|---:|---:|---:|---:|---:|---:|
|North|7273|32.6|29.6|3.8|12.3|.396|
|South|14779|16.8|20.5|2.0|7.4|.359|
|Gulf Stream|162|31.9|19.2|2.4|13.4|.588|
|Extension|194|12.6|11.0|2.7|8.4|.893|
|Kuroshio|679|9.2|10.7|1.0|4.1|.749|
|Agulhas|941|9.8|10.5|1.6|4.3|.619|
|Supported interior|18598|22.1|23.6|2.5|8.4|.384|
|H <50 m|597|50.6|39.1|10.2|36.3|.298|
|50–<150 m|14964|25.8|27.5|2.9|10.1|.375|
|≥150 m|6491|13.6|14.6|1.4|4.8|.372|
|Full active footprint|21234|23.3|24.6|2.7|9.3|.374|
|Partial active footprint|818|57.5|53.2|8.4|31.4|.209|

Full means active area fraction ≥.999999, not Q clipping or a QC class.
Partial is just 3.36 million km², 61% northern vs 33% full, mean H 77 vs
135 m, B Argo variance .103 vs .183 K². Changing membership changes the
comparison without changing observations. Shallow and partial exceptions
matter locally, not enough to drive the total. Interior and both hemispheres
retain deficits; overlapping regions are not additive or independent.
No claim that poor sampling is geographically excluded.

**Time.** Rectangular monthly FFT after centring, one-sided Parseval
weights (DC excluded, Nyquist once). Fast >1 through 6 cycles/year;
1/7 through 1; slower positive frequencies only where represented. L
retains 9.39/41.65/32.53%, respectively; only two slow bins, no >7-year
estimate from five years. Fast 1–4° retention B/L/Q120 1.22/1.21/.94%.
Calendar fits remove seasonal harmonics and some stochastic power. Common
refit B/L local 24.58/24.56%, fast 9.18/9.09%; changing Argo alone to
2008–18 gives 23.93/24.59%, fast 9.60/9.24%. L first/last 60 months
27.40/22.13%, fast 11.31/7.77%: no resolution of the gap as the array
matures, but climate and model state also change. Matched three-month
boxcar (valid centres, changed record and frequencies) raises B/L/Q local
to 32.94/32.72/36.03%, fast to 14.12/13.55/17.89%. This changes the
target, not evidence that RG uses that filter.

Q120 B endpoint local/mean/departure 23.46/86.22/6.00%, mean proxy
21.75/80.46/5.42%, uniform boundary trapezoids 21.75/80.45/5.42%.
Only Feb 2008 and Feb 2009 have dense half-day integration (dense versus
two-point RMS .00276/.01581 K); 58 proxies remain. Trapezoids suppress
monthly Nyquist, not the response of exact interval means. Supplied rather
than refitted references give 19.71/77.43/5.03%. Q90 mean/departure
79.82/5.08%. Omitting paired 12-month blocks (refit Q, no spectra across
splices) gives Q120 mean 48.7–102.1%, departures 2.4–7.6%, B local
20.1–25.5%, L 24.0–25.8%. A03 paired one/two-year resampling spans
.71–13.79% Q departure retention; its overlapping 120-month L blocks
give 8.9–10.6% fast retention. These are descriptive sensitivities, not
confidence intervals. Shifted partitions and complete supports address
spatial dependence without treating mapped pixels as independent blocks.

**ECCO.** Q3 matched ECCO V4r4 mean local/mean/departure .16122/.11059/
.05063 K² (37.28/117.49/14.96%); endpoint 39.00/123.51/15.48%;
complete mean 39.34/122.14/12.43%. Regional amplitude can exceed Argo
while contrasts remain weak. B proxy versus ECCO departure r=.249 in
Q3. [ECCO Consortium, V4r4](https://ecco-group.org/products-ECCO-V4r4.htm)
uses Argo constraints. Different dynamics, sampling, smoothing and shared
information preclude treating it as independent truth or triple collocation.
V04-A/B observed subsurface inputs, G/G2 lifting and budget derivatives,
K/L windows and O/P/Q process evidence do not supply independent errors.
Neither numerical attenuation (A04) nor atmospheric representation (A05)
is assigned the residual by subtraction.

## Required uncertainty, not measured error

For any **same** weighted, centred transformation (including projection
residual or Fourier band), write O=T+ε. Then O variance equals T variance
plus error variance plus twice their covariance. Let g=V_O−V_M. Under
zero truth–error covariance, attributing fraction f of a positive gap
requires Vε=fg, SD=√(fg), shares fg/V_O and √(fg/V_O) of observed variance
and SD. For full closure assume true and model amplitudes equal. For any
covariance the triangle and reverse triangle inequalities in this weighted
space give |σO−σM| ≤ σε ≤ σO+σM. For positive g and truth–error correlation
ρ, full closure requires σε=√(g+ρ²V_M)−ρσM: B local .2185/.3718/.6328 K
for +1/0/−1. These bounds are necessary for amplitude, not sufficient for
agreement with the model's actual pattern.

|Transformed quantity|B required K|L required K|Q120 required K|Q120 arbitrary-covariance range K|
|---|---:|---:|---:|---:|
|Local|.372|.393|.582|.351–.964|
|Region mean|.021|.066|.136|.032–.582|
|Departure|.371|.388|.566|.446–.717|
|1–2°|.173|.172|.320|.281–.363|
|2–4°|.201|.200|.304|.250–.369|
|1–4°|.265|.264|.441|.375–.519|
|Fast local|.294|.294|.499|.374–.666|
|1–7 years|.228|.202|.299|.133–.672|
|>7 years|—|.166|—|—|

[Full ledger](../runs/a06/moments.csv) gives every fraction, both bounds,
cross-moment, centred discrepancy and feasibility per method, band, support
and origin. Example Q120 **departure** (not instrument accuracy):

|Gap assigned|K²|RMS K|% observed variance|% observed SD|
|---|---:|---:|---:|---:|
|25%|.0800|.283|23.64|48.62|
|50%|.1600|.400|47.29|68.77|
|75%|.2400|.490|70.93|84.22|
|100%|.3200|.566|94.58|97.25|

B local needs .13827 K² (76.31%); L .15473 (75.12%); Q mean just
19.54%. B/L fast require 90.51/90.61%, 1–4° 97.22/96.87%. Negative
gaps (including ECCO Q mean and 1,321 B, 838 L local cells) cannot be
closed by added independent noise. Signed gaps kept, thresholds absent,
not zero. No compatible measured error distribution supports assigning
these amounts, nor is there a measured upper bound excluding them.

If errors also have zero covariance with M, r(M,T)=r(M,O)σO/σT with
σT²=V_O−fg. Use pooled inner products, not averages of local correlations.
Full closure implies B local .301→.618, Q local .268→.575, mean .577→.643,
departure .069→.295, 1–4° −.027→−.166, fast local .258→.918.
Thus matching variance can leave very poor correspondence. L whole-domain
mean −.283→−1.031 is **impossible** under these assumptions, not perfect
anticorrelation. Undefined denominators blank (floor 10⁻¹²), no clipping.
Even feasible individual corrections need not arise from one covariance.
If T=M pointwise, ε must instead equal the full residual: B local .414 K,
Q local/mean/departure .647/.269/.588 K with precisely the missing space-time
pattern. Neither independence nor such a pattern is observed.

### Covariance accounting

For operator L use LΣLᵀ and weighted trace, not a local variance subtraction.
At fixed coordinates, linearize θ with J=(∂θ/∂T, ∂θ/∂SA·∂SA/∂SP);
retain cross terms in JΣJᵀ, then apply vertical and overlap coefficients w
to obtain wᵀΣθw. No T/SP error model for numerical propagation. Conditional
equal marginal θ variance with independent levels gives multipliers
Σw²=.029–.421, perfect positive coherence 1. Independence is not a
minimum: cancellation is possible. Shared mapped levels across native
overlaps use combined coefficients, not independent copies.

[Unit gains](../runs/a06/gain.csv) start instead at fixed-layer monthly
inputs. Apply the 180-month calendar residual matrix then window selection
and centring, or the Q 60-month calendar residual directly. For white input,
calendar fitting over n years gives variance factor 1−1/n, same-month
off-diagonal −1/n (Q correlation −.25). Persistent offsets vanish; shared
reference errors need not vanish for other windows. B local/fast gains
.9222/.7667; Q .8000/.6667. Within groups independent equal spatial
variance scales by squared normalized weights; Q mean gain .00669 versus
.800 for common time-varying error. Q 1–4° gain .7007 versus **zero**;
spatially common error cancels in all departures. A coherent fast sinusoid
can concentrate energy where white noise spreads it. These separate
scenarios are dimensionless responses, not priors or empirical bounds.

## Uncertainty inventory

S/T/Z describe plausible dependence across space, time and depth, not
estimated correlations. + and − identify ways variability can rise or fall.
K denotes effects on temperature unless otherwise specified. Do not sum rows.

|Source and evidence|S / T / Z|Bias; + inflation / − suppression|Status|
|---|---|---|---|
|Instrument T, SP (°C, PSS-78)|float track / drift / sensor|offset; + scatter / − response lag|unresolved|
|Profile QC (flags absent)|region / era / cast|selection; + outliers / − rejected extremes|unresolved|
|SA and θ conversion (K)|position / water mass / pressure|convention; + or − covarying correction|convention tested, covariance unknown|
|Pressure samples (dbar→m)|regime / season / adjacent|unresolved curvature; + alias / − smoothing|coarsening tested|
|Layer quadrature (K)|footprint / season / shared levels|cap bias; + gradients / − averaging|tested; unit gains|
|Horizontal mapping (K)|neighbourhood / changing array / levels|front displacement; + alias / − smoothing|documented, kernel unknown|
|Temporal mapping (K)|tracks / window / casts|phase; + leakage / − averaging|window unresolved|
|Background (K)|basin / early years / profile|warm pull; + drift / − shrinkage|documented risk|
|Sampling (counts)|regional / era / penetration|selection; + undersampling noise / − prior pull|global history only|
|Resolution (km)|latitude / era / level|scale mismatch; + alias / − blurred fronts|aggregation tested, effective scale unknown|
|Month representation (K)|currents / boundaries / layer|phase; + endpoint extremes / − trapezoids|two dense checks, proxies|
|Climatology (K)|shared map / same month / integrated|reference bias; + mismatch / − fitted power|refits and unit scenarios|
|Support (m², m³)|coasts / fixed mask / H|composition; + or − regional mix|matched and restricted|
|Winter H (m)|climatology / fixed / base gradient|depth bias; + shallow response / − dilution|V04-M sampled, true H unknown|

## Decision and preservation

[48 registered checks](../runs/a06/decision.json): local, departure, 1–4°
and fast local for B, L, modern and Q120, each against cap, coarsening
and common refit (Q: complete support instead). Maximum retention 25.38%;
largest change 1.66 percentage points, below 50% and 10-point screens.
No defect. Small-scale deficiency is robust **against RG**; aliasing could
overstate it, smoothing understate it. Regional mean conclusions remain
box- and period-specific. No further observational work essential before
V05 for this descriptive claim. Attribution to true ocean variability would
require independent held-out profiles with times, positions, QC and depth
coverage plus mapping weights or validated joint error ensembles through
this same operator. No such acquisition authorized. Recommend **A07, F04
feedback identification** only; not begun. V04-R historical visualization
and scientific replay remains planned after the audit series before deferred
V05. A05–A05c remains closed.

### Reproduction and products

In an isolated copy of the exact base with authenticated retained data,
overlay only A06 code, test and config (not live documentation). Use the
original [declaration](../runs/a06/declaration.json) in an otherwise empty
runs/a06 directory: free space is machine-specific, so do not regenerate
that identity. Original first command was `.venv/bin/python -Bu experiments/a06.py`
(freeze and baseline). For replay instead:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg MPLCONFIGDIR="$TMPDIR/a04mpl"
export SSTA_A02B_HISTORY=1 SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1
export SSTA_A05B_HISTORY=1 SSTA_A05C_HISTORY=1 SSTA_A06_HISTORY=1
PYTHONPATH=experiments:src .venv/bin/python -Bu -c 'import a06 as a; a.a03.verify(a.read(a.D/"declaration.json")["inputs"]); a.baseline()'
.venv/bin/python -Bu experiments/vertical_a06.py bench
.venv/bin/python -Bu experiments/vertical_a06.py full
.venv/bin/python -Bu experiments/analyse_a06.py
.venv/bin/python -Bu experiments/assess_a06.py
.venv/bin/python -Bu experiments/plot_a06.py
.venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_{observation_uncertainty,argo_fixed_layer,argo_thermodynamics,spatial_temporal,ecco_comparison,ecco_fixed_layer,ecco_reconstruction,long_reference_analysis,long_historical_reference,fixed_layer_depth_audit,fixed_layer_baseline,observed_heat_budget,transport_representativeness,historical_work,connectivity_response,reference_integrity,pressure_ridge,constrained_pressure,atmosphere_skill}.py tests/test_wet_faces.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

Measured with /usr/bin/time -l: [preflight](../runs/a06_preflight.log)
22.42 s; [two-month benchmark](../runs/a06/bench.log) 4.69 s, .711 GB;
[180 months](../runs/a06/vertical.log) 21.53 s, .908 GB;
[analysis](../runs/a06/analysis.log) 43.83 s, 1.913 GB peak RSS;
assessment 1.63 s, final plates 4.85 s. About 84 MB retained versus
1 GB target, 192 GiB initially free. [Regression](../runs/a06/verified.log)
185 passed; initial synthetic exact −1 comparison encountered a 2×10⁻¹⁶
roundoff difference; fixed only that new test. [Style](../runs/a06/style.log)
clean. An additional [byte replay](../runs/a06/replay.log) stopped at a
different moments CSV hash. A [full numerical replay](../runs/a06/replication.log)
verified all 20,390 rows: maximum variance-gap difference 2.78×10⁻¹⁷ K²,
largest difference in any column 1.19×10⁻¹⁴ (implied correlation), no
changed feasibility flags. Other scientific products including the decision
were byte-identical. The original hashes stand. [Completion receipt](../runs/a06/completion.json)
binds products and authorized history/register transitions.

[Vertical RMS](../runs/a06/sensitivity.csv), [composition](../runs/a06/support.csv)
(instantaneous spatial variance, temporal variance, area-mean cell r and
uncentred discrepancy), [pairs](../runs/a06/structure.csv), [maps](../runs/a06/maps.npz).
Origins 0/1; group Global means common extratropical support. Saved figures
(PDF, PNG and inspected proofs): [chain and evidence](../runs/a06/figures/chain.pdf),
[support](../runs/a06/figures/support.pdf), [processing](../runs/a06/figures/processing.pdf),
[aggregation](../runs/a06/figures/scale.pdf), [regions](../runs/a06/figures/regions.pdf),
[Atlantic](../runs/a06/figures/north.pdf), [conditional thresholds](../runs/a06/figures/thresholds.pdf),
[required versus actual discrepancy](../runs/a06/figures/required.pdf).
