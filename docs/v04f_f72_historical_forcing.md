# V04-F — Controlled historical F72 atmospheric forcing experiment

**Scientific execution and analysis completed 6 December 2026.** All original
physical/numerical gates pass. F72 is not promoted: useful variance gains do not
resolve the structural and deep-H limitations. The unrelated layout blocker was
resolved by an explicitly authorized byte-preserving relocation; all 553 Python
tests pass. Final preservation and publication identities are retained with the
experiment, without changing any scientific result or rerunning integration.

## Question and controlled design

Does V04-E's saved direct joint F72 primary tendency-norm representation improve
the model's *actual temperature response*, not just forcing reconstruction?
Compare one new F0 trajectory with contemporary B0 (annual24), D0 (raw ERA5) and
Argo A on exactly the original O02 support. B0, D0 and their matched controls are
reused by reference, never rerun. All ocean trajectories start at exactly zero
on 1 February 2008, retain 61 endpoints across 60 real-calendar intervals, and end
on 1 February 2013. Statistical samples exclude initialization and compare the
60 month-end model states with mapped monthly Argo estimates for
February 2008–January 2013; these temporal meanings are different.

The [configuration](../configs/v04f_f72_historical_forcing.toml) preserves one
prognostic fixed-layer anomaly, geographically varying time-independent
late-winter H, original physical area/volume geometry, CNES/E3 mean circulation,
paired horizontal transport and vertical exchange, zero incoming subsurface
anomaly, rho=1025 kg/m³, cp=3990 J/(kg K), gamma=16.072239642825945 W/(m² K),
kappa=1000 m²/s and the original artificial horizontal boundary treatment.
Half-day CN/ABA, CFL 0.25, CG rtol 1e-14, original physical guards and bounded
half/quarter-day thresholds remain unchanged. No mechanism, parameter, mask,
solver tolerance or forcing amplitude is adjusted.

A fresh F72 no-advection/no-obduction control retains the same heating, damping
and diffusion. Its float64 endpoints supply physical-time interpolation at
artificial horizontal inflow faces for F0. Changing the atmosphere therefore
also changes this external reservoir: response differences cannot be attributed
exclusively to local atmospheric heating.

## Saved source identity, dimensions and validation

Use only V04-E's saved `north_recommended_basis.nc` and
`south_recommended_basis.nc` under the existing
[V04-E product directory](../runs/scientific_analysis/v04e_atmospheric_representation/).
No EOF, rank, weight, regression or coordinate normalization is fitted again.
Each hemisphere uses 72 modes (144 total), with original ordered mode and cell
coordinates, original source masks and separate turbulent/Ekman channels.

The saved historical coordinate is **K/day**, and its coefficient is
**W/m² per coordinate unit**. The coefficient-coordinate contraction directly
produces signed W/m² fields for the existing explicit monthly source interface.
There is no need to convert to dimensionless PCs, no second standardization,
no additional fixed-H factor and no restored mean/intercept. The original
shared-polar thermal representation and physical volume geometry are retained.
Zero coordinates produce exactly zero on active cells; inactive values remain
missing. Independent modewise summation verifies direct runtime contractions.
The original finite-window offsets are not recentered or rescaled.
Atmospheric targets retain their January 1979–October 2026 calendar climatologies;
the fixed background gradient and mean Ekman conventions retain 1979–2025.
Argo retains its January 2004–December 2018 local calendar anomaly reference.
The source masks, support qualifications and original ERA5/Argo conventions are
not replaced by experiment-period centering.

Before integration, all original V04-E overlap component/combined signed means,
local and regional variances, 12-lag local/regional ACFs and covariances with the
unchanged existing incoming-source diagnostic are reproduced from the saved
physical basis on the original O02 physical-volume observation operator.
For combined forcing the recovered local variance is
3.495974102827787e-5 (K/day)² and signed area-weighted mean is
-0.0005229866519719637 K/day. These are forcing statistics, not temperature results.

Historical coordinates project observed heating onto a full-record basis.
This is a historical representation experiment, not independent forecasting,
held-out ocean validation, stochastic simulation or independently identified
atmospheric forcing. Raw turbulent exchange contains SST-dependent feedback while
explicit gamma remains active. That ambiguity is not removed by a better basis.
D0 is a diagnostic comparison, not a mathematical upper bound.

## Numerical verification and independent physical accounting

The same fresh half-day control history is used in both resolutions. Bounded
checks cover February 2008 from zero and February 2009 from the actually developed
half-day F0 state, separately in both hemispheres. All original scopes and common
completed half-day dates must pass RMS <=0.005 K, area-weighted p99 <=0.01 K and
local maximum <=0.05 K. Refinement states are not spliced into production.

Every accepted control/F0 month is independently checked using actual
calendar durations: turbulent/Ekman source energies in J, signed heat-rate/tendency
scaling including shared poles, float64 states and cellwise closure from actual
saved integrated increments plus numerical residual. The original stepper,
physical guards and case-summary checks are reused. A material failure stops
production without changing thresholds or physics.

## Analysis definitions and qualifications

Use the original 22,052 O02 common footprints, physical-volume observation
operator, physical-overlap-area statistical weights, original basin/distance/
direction pairs, observed EOF basis and original interior/boundary classifications.
Population local temporal variance, its square-root RMS variability, area-mean
local standard deviation and variance of a regional-mean series remain distinct.
Retain distributions/extremes, lags 1–12, absolute EOF energies/fractions,
observed-basis projections/subspace agreement, native roughness/texture and
calendar-removal/first-year-exclusion/interior/boundary sensitivities.

Effective-H bins are unchanged: H<50 m, 50<=H<150 m and H>=150 m. Evaluate every
principal basin and H group, not only aggregate extratropical variance. The
five-year ocean record resolves subannual and roughly 1–5-year variability, not
periods longer than seven years. V04-E's full-record spectral evidence is
context, not long-period ocean validation.

Retain finite fields F0-B0, D0-B0 and D0-F0, their patterns/persistence and the
exact population identity Var(T+delta)=Var(T)+Var(delta)+2Cov(T,delta), including
the **signed** covariance. Nonlinear limiting prevents an assumption of exact
dynamical superposition. Compare actual atmospheric source covariance with
response covariance. Reuse V03-C finite-interval quadratic allocations of actual
integrated increments, applying the volume observation operator before products.
These K² allocations are neither signed physical heat content in J nor a
unique decomposition of time-averaged variance. Compare all three matched
controls and their full trajectories, including changed artificial-boundary
import/export ledgers.

## Preservation, attempts and resource policy

The completed preflight is reused at unchanged source commit
`136c6cc55a917ded6ddf43c100f534b9034e6367`: 34,473 inherited records,
1,016 sealed records, 19 forcing inputs, 32 external inputs and original execution
archives passed; saved scientific checks include 2,268 covariance identities.
Globetest remains read-only at its recorded HEAD/status/ignore hash.

The exact two live-document changes authorized in provenance Section 25 are
accounted for by [the scoped verifier](../src/ssta_model/historical_document_versions.py).
Original document bytes are verified against Git revision
`d3064450863e37f26c9782d8bd186f9944815a62` and original recorded SHA-256s.
Only exact authorized path/historical-hash/current-hash relationships are allowed;
unknown document versions and all scientific mismatches remain errors. Original
manifests and execution archives are never rewritten. Final maintained-document
versions receive a separate receipt, not replacement historical fingerprints.

Initial source verification stopped on a metrics-schema lookup (`F72` instead
of the saved `overlap / F72` key), before production. The failed log and archived
source are retained. A recorded recovery corrected only that lookup and repeated
the unfinished verification; all source-statistic checks then passed. Production
sources remain fixed during integration; analysis is drafted outside the source
tree and is archived separately when installed after production.

Pre-execution estimate: roughly 30 minutes of integration/checks, 2.5 GB peak
memory, conservative 3 GB incremental storage allowance (accepted by the user).
Retain full-precision states, actual integrated increments and compact ledgers;
reuse geometry, bases, observations and prior trajectories by reference. No
forcing cubes, raw-input copies, unnecessary stage histories or earlier
scientific products are regenerated. Generated outputs remain under the ignored
[V04-F directory](../runs/scientific_analysis/v04f_f72_historical_forcing/).
Publication uses explicit tracked paths only, per M01.

## Central contemporary temperature comparison

| Metric | B0 | F0 | D0 | Argo_A |
|---|---|---|---|---|
| Mean local variance, K² | 0.0429201 | 0.0607195 | 0.0660846 | 0.181189 |
| RMS variability, K | 0.207172 | 0.246413 | 0.257069 | 0.425663 |
| Mean local standard deviation, K | 0.184928 | 0.221847 | 0.232445 | 0.37177 |
| Regional-mean variance, K² | 0.000598186 | 0.000864956 | 0.000830842 | 0.00102579 |
| Mean local lag1 | 0.793537 | 0.763488 | 0.739783 | 0.575925 |
| Regional lag1 | 0.925296 | 0.922122 | 0.912178 | 0.826938 |
| EOF1 energy, K² | 0.012167 | 0.0134918 | 0.0134658 | 0.0188873 |
| EOF1 fraction | 0.283479 | 0.222198 | 0.203767 | 0.104241 |
| EOF5 fraction | 0.739508 | 0.615127 | 0.575251 | 0.359445 |
| Observed-five-pattern projected variance, K² | 0.010986 | 0.0108789 | 0.0104115 | 0.0318752 |
| Five-EOF subspace mean cos² | 0.228599 | 0.207421 | 0.184747 | 1 |
| Variance-pattern correlation | 0.242935 | 0.251657 | 0.265111 | 1 |
| Signed area/time mean, K | 0.00316599 | -0.0835423 | -0.0875508 | -0.0353249 |
| Raw p01, K | -0.663334 | -0.862182 | -0.891586 | -1.23255 |
| Raw p99, K | 0.647061 | 0.634442 | 0.651647 | 1.21046 |

## Depth, basin and support dependence

| Group: variance K² | B0 | F0 | D0 | Argo_A | F0 / Argo | (F0−B0)/(D0−B0) |
|---|---|---|---|---|---|---|
| Global | 0.0429201 | 0.0607195 | 0.0660846 | 0.181189 | 0.335117 | 0.768393 |
| North Atlantic | 0.0705314 | 0.083953 | 0.0875665 | 0.249427 | 0.336584 | 0.787882 |
| North Pacific | 0.0840152 | 0.106374 | 0.116011 | 0.244066 | 0.435842 | 0.698822 |
| South Atlantic | 0.0268778 | 0.0361107 | 0.0396544 | 0.206617 | 0.174771 | 0.722638 |
| Southern Indian Ocean | 0.0265141 | 0.0446401 | 0.0511336 | 0.201085 | 0.221996 | 0.736246 |
| H_lt50 | 0.09087 | 0.161136 | 0.183764 | 0.179761 | 0.896393 | 0.756414 |
| H_50_150 | 0.0486892 | 0.0696392 | 0.0757812 | 0.188979 | 0.368502 | 0.773289 |
| H_ge150 | 0.0217055 | 0.0249819 | 0.026282 | 0.15994 | 0.156196 | 0.715915 |
| fully_supported_interior | 0.0418872 | 0.0560646 | 0.0601123 | 0.189648 | 0.295624 | 0.777903 |
| support_boundary_adjacent | 0.0499508 | 0.0933814 | 0.108892 | 0.12564 | 0.743249 | 0.736846 |

## Complete local and regional persistence

| Group / record | Local ACF lags 1–12 | Regional ACF lags 1–12 |
|---|---|---|
| Global / B0 | 0.793537, 0.607326, 0.453214, 0.330479, 0.221461, 0.114475, 0.0340781, -0.0231234, -0.0664235, -0.108632, -0.124679, -0.145201 | 0.925296, 0.795528, 0.646176, 0.498436, 0.359934, 0.218151, 0.0661033, -0.0694252, -0.15244, -0.166295, -0.138619, -0.0866101 |
| Global / F0 | 0.763488, 0.559572, 0.399743, 0.277027, 0.179561, 0.0808235, 0.015116, -0.0443829, -0.0828377, -0.120332, -0.138271, -0.149351 | 0.922122, 0.816232, 0.705084, 0.615445, 0.524875, 0.456404, 0.329327, 0.223725, 0.164537, 0.114897, 0.0660247, 0.0453509 |
| Global / D0 | 0.739783, 0.524209, 0.362612, 0.242208, 0.147262, 0.0523067, -0.0102845, -0.0622641, -0.0973551, -0.132046, -0.151617, -0.161666 | 0.912178, 0.797885, 0.681924, 0.558383, 0.434221, 0.326909, 0.180149, 0.0636167, 0.0242047, -0.0164, -0.0496959, -0.0295393 |
| Global / Argo_A | 0.575925, 0.362473, 0.261657, 0.193207, 0.137264, 0.0927787, 0.0534038, 0.0192216, -0.00566148, -0.0364056, -0.0736913, -0.116552 | 0.826938, 0.734331, 0.649429, 0.549103, 0.421061, 0.3445, 0.259375, 0.117732, -0.00595738, -0.0654748, -0.142629, -0.186184 |
| H_lt50 / B0 | 0.739248, 0.514354, 0.340179, 0.177948, 0.063442, -0.0217389, -0.062094, -0.0912204, -0.104847, -0.133676, -0.160332, -0.199925 | 0.746276, 0.50686, 0.287534, -0.00728541, -0.147969, -0.219975, -0.282492, -0.273177, -0.238705, -0.250875, -0.299689, -0.344606 |
| H_lt50 / F0 | 0.662707, 0.428347, 0.281478, 0.153877, 0.0862062, 0.0217197, -0.0129739, -0.0438052, -0.0633765, -0.0557822, -0.0733819, -0.0812872 | 0.775489, 0.683746, 0.604454, 0.478347, 0.415977, 0.410487, 0.31128, 0.180373, 0.140925, 0.0753333, -0.0160591, -0.0353257 |
| H_lt50 / D0 | 0.648102, 0.399921, 0.258625, 0.127959, 0.051587, -0.0106786, -0.0411197, -0.0813583, -0.103887, -0.0900874, -0.0982581, -0.091971 | 0.752983, 0.651064, 0.575851, 0.434556, 0.385457, 0.395156, 0.306307, 0.165206, 0.140129, 0.0724639, -0.0257098, -0.0405791 |
| H_lt50 / Argo_A | 0.566462, 0.339671, 0.216043, 0.143613, 0.0991483, 0.084931, 0.0758795, 0.0544781, 0.0189674, -0.0223748, -0.0617229, -0.0817103 | 0.734467, 0.547185, 0.358904, 0.286303, 0.277353, 0.469481, 0.509198, 0.472408, 0.298345, 0.195083, 0.156622, 0.192857 |
| H_50_150 / B0 | 0.795094, 0.616199, 0.464315, 0.345096, 0.245113, 0.144217, 0.0599778, 0.000594667, -0.0438242, -0.0881947, -0.105861, -0.128699 | 0.933072, 0.820753, 0.695643, 0.585594, 0.496141, 0.396648, 0.273845, 0.149855, 0.062618, 0.0278682, 0.0335944, 0.0482564 |
| H_50_150 / F0 | 0.756476, 0.554833, 0.396766, 0.276473, 0.184937, 0.090755, 0.0266404, -0.0330457, -0.0709504, -0.111853, -0.13103, -0.144126 | 0.929597, 0.822961, 0.71109, 0.624257, 0.559871, 0.517392, 0.433259, 0.346941, 0.271005, 0.202814, 0.139331, 0.0786523 |
| H_50_150 / D0 | 0.73538, 0.521572, 0.360407, 0.240527, 0.1526, 0.0641919, 0.00475432, -0.0468588, -0.0809131, -0.116381, -0.137145, -0.148657 | 0.916982, 0.795909, 0.664056, 0.540136, 0.440998, 0.372722, 0.280216, 0.19613, 0.144416, 0.0828186, 0.0250311, -0.00870738 |
| H_50_150 / Argo_A | 0.6, 0.381472, 0.273459, 0.199416, 0.142298, 0.0932909, 0.0498583, 0.0125842, -0.0133919, -0.0454423, -0.079766, -0.120939 | 0.839772, 0.724177, 0.613811, 0.478063, 0.329175, 0.223808, 0.152485, 0.0239055, -0.0927359, -0.163909, -0.258322, -0.32818 |
| H_ge150 / B0 | 0.795325, 0.593334, 0.435338, 0.307355, 0.174121, 0.0479581, -0.0263535, -0.0806971, -0.124239, -0.162, -0.17241, -0.184436 | 0.838756, 0.615442, 0.445673, 0.256836, 0.0548159, 0.0012268, 0.0212483, -0.00615124, -0.0328225, -0.0161031, -0.0174081, 0.00284031 |
| H_ge150 / F0 | 0.794023, 0.587264, 0.421141, 0.292313, 0.175219, 0.0601344, -0.0134173, -0.0756056, -0.117683, -0.150851, -0.165423, -0.171319 | 0.739917, 0.433781, 0.147613, -0.0490373, -0.15948, -0.0908595, -0.0161783, 0.0232591, 0.0440661, 0.0414947, -0.0519319, -0.0520327 |
| H_ge150 / D0 | 0.762132, 0.545348, 0.380295, 0.259598, 0.143285, 0.0266822, -0.0481698, -0.102469, -0.141813, -0.179789, -0.197355, -0.20521 | 0.797423, 0.560617, 0.370801, 0.20521, 0.129147, 0.142317, 0.180525, 0.18076, 0.14464, 0.0421515, -0.0695587, -0.0673769 |
| H_ge150 / Argo_A | 0.510818, 0.312807, 0.234318, 0.181687, 0.127688, 0.0922481, 0.060636, 0.0335227, 0.0128314, -0.0131381, -0.0583335, -0.108389 | 0.741322, 0.542378, 0.344137, 0.326878, 0.364255, 0.462229, 0.491893, 0.445806, 0.386178, 0.305368, 0.342457, 0.319394 |

## Original spatial distance and direction bins

| Basin / direction / record | 0–100 km | 100–200 | 200–400 | 400–800 | 800–1600 | 1600–3200 |
|---|---|---|---|---|---|---|
| North Atlantic / all / B0 | 0.993708 | 0.970678 | 0.892989 | 0.739611 | 0.421328 | 0.0356349 |
| North Atlantic / all / F0 | 0.990995 | 0.967945 | 0.891754 | 0.725512 | 0.387403 | -0.00109429 |
| North Atlantic / all / D0 | 0.984231 | 0.951672 | 0.849979 | 0.668316 | 0.346217 | 0.013971 |
| North Atlantic / all / Argo_A | 0.884899 | 0.75618 | 0.585194 | 0.460998 | 0.233029 | 0.00503252 |
| North Atlantic / zonal / B0 | 0.993708 | 0.979631 | 0.938713 | 0.857256 | 0.621935 | 0.270128 |
| North Atlantic / zonal / F0 | 0.990995 | 0.973815 | 0.925629 | 0.829043 | 0.575885 | 0.297528 |
| North Atlantic / zonal / D0 | 0.984231 | 0.953903 | 0.878041 | 0.764613 | 0.50315 | 0.239636 |
| North Atlantic / zonal / Argo_A | 0.884899 | 0.743917 | 0.601844 | 0.507848 | 0.318727 | 0.121344 |
| North Atlantic / meridional / B0 | unsupported | 0.971773 | 0.860449 | 0.642498 | 0.235447 | -0.0217586 |
| North Atlantic / meridional / F0 | unsupported | 0.972939 | 0.863613 | 0.630294 | 0.198225 | -0.202264 |
| North Atlantic / meridional / D0 | unsupported | 0.962629 | 0.830191 | 0.581895 | 0.177319 | -0.135912 |
| North Atlantic / meridional / Argo_A | unsupported | 0.829757 | 0.557071 | 0.415431 | 0.15449 | -0.0756063 |
| North Pacific / all / B0 | 0.992735 | 0.979063 | 0.924311 | 0.800408 | 0.520294 | 0.116208 |
| North Pacific / all / F0 | 0.989188 | 0.973516 | 0.908399 | 0.766898 | 0.489678 | 0.140125 |
| North Pacific / all / D0 | 0.978172 | 0.944826 | 0.82709 | 0.647633 | 0.409249 | 0.112424 |
| North Pacific / all / Argo_A | 0.877948 | 0.791323 | 0.602265 | 0.475365 | 0.285979 | 0.0400742 |
| North Pacific / zonal / B0 | 0.992735 | 0.983021 | 0.937496 | 0.846449 | 0.600125 | 0.169129 |
| North Pacific / zonal / F0 | 0.989188 | 0.975966 | 0.919399 | 0.806324 | 0.587027 | 0.209334 |
| North Pacific / zonal / D0 | 0.978172 | 0.951153 | 0.848073 | 0.694704 | 0.501173 | 0.169219 |
| North Pacific / zonal / Argo_A | 0.877948 | 0.766169 | 0.600218 | 0.5091 | 0.365417 | 0.119301 |
| North Pacific / meridional / B0 | unsupported | 0.981986 | 0.914383 | 0.755697 | 0.441529 | 0.0868087 |
| North Pacific / meridional / F0 | unsupported | 0.978795 | 0.899985 | 0.729924 | 0.392454 | 0.0782415 |
| North Pacific / meridional / D0 | unsupported | 0.954011 | 0.809717 | 0.612338 | 0.319718 | 0.0530616 |
| North Pacific / meridional / Argo_A | unsupported | 0.851029 | 0.59396 | 0.443243 | 0.206934 | -0.0162959 |
| South Atlantic / all / B0 | 0.990238 | 0.970744 | 0.908773 | 0.803583 | 0.546204 | 0.105941 |
| South Atlantic / all / F0 | 0.986141 | 0.961687 | 0.883786 | 0.741232 | 0.461815 | 0.0406375 |
| South Atlantic / all / D0 | 0.975171 | 0.933106 | 0.807242 | 0.644771 | 0.384694 | 0.0449295 |
| South Atlantic / all / Argo_A | 0.875363 | 0.745566 | 0.527598 | 0.414311 | 0.246252 | 0.0460236 |
| South Atlantic / zonal / B0 | 0.990238 | 0.974375 | 0.934387 | 0.863721 | 0.646609 | 0.128612 |
| South Atlantic / zonal / F0 | 0.986141 | 0.966257 | 0.913611 | 0.810996 | 0.555788 | 0.0359651 |
| South Atlantic / zonal / D0 | 0.975171 | 0.93588 | 0.844265 | 0.720764 | 0.472008 | 0.0191128 |
| South Atlantic / zonal / Argo_A | 0.875363 | 0.71664 | 0.524673 | 0.437045 | 0.292076 | 0.0637482 |
| South Atlantic / meridional / B0 | unsupported | 0.975783 | 0.889027 | 0.752325 | 0.455202 | 0.137452 |
| South Atlantic / meridional / F0 | unsupported | 0.970631 | 0.860347 | 0.667748 | 0.358235 | 0.107579 |
| South Atlantic / meridional / D0 | unsupported | 0.947601 | 0.775114 | 0.572534 | 0.294334 | 0.125292 |
| South Atlantic / meridional / Argo_A | unsupported | 0.833297 | 0.521089 | 0.386864 | 0.191828 | 0.0455031 |
| Southern Indian Ocean / all / B0 | 0.992439 | 0.971639 | 0.906768 | 0.766614 | 0.468632 | 0.0240013 |
| Southern Indian Ocean / all / F0 | 0.987221 | 0.961703 | 0.879563 | 0.714526 | 0.384016 | -0.0100617 |
| Southern Indian Ocean / all / D0 | 0.969958 | 0.925731 | 0.79053 | 0.613915 | 0.333086 | -0.00303903 |
| Southern Indian Ocean / all / Argo_A | 0.866233 | 0.707217 | 0.459668 | 0.332583 | 0.184346 | 0.02942 |
| Southern Indian Ocean / zonal / B0 | 0.992439 | 0.977511 | 0.937399 | 0.853624 | 0.607453 | 0.0762331 |
| Southern Indian Ocean / zonal / F0 | 0.987221 | 0.966475 | 0.912654 | 0.808336 | 0.514306 | 0.0610897 |
| Southern Indian Ocean / zonal / D0 | 0.969958 | 0.924554 | 0.822788 | 0.704138 | 0.448852 | 0.0595595 |
| Southern Indian Ocean / zonal / Argo_A | 0.866233 | 0.662861 | 0.44687 | 0.365186 | 0.195298 | 0.0162137 |
| Southern Indian Ocean / meridional / B0 | unsupported | 0.975481 | 0.877224 | 0.679544 | 0.348431 | 0.0185994 |
| Southern Indian Ocean / meridional / F0 | unsupported | 0.967599 | 0.852154 | 0.629796 | 0.276732 | -0.0615353 |
| Southern Indian Ocean / meridional / D0 | unsupported | 0.939968 | 0.76685 | 0.529661 | 0.231011 | -0.0395276 |
| Southern Indian Ocean / meridional / Argo_A | unsupported | 0.810143 | 0.450515 | 0.307904 | 0.173598 | 0.0415879 |

## Absolute EOF spectra and observed-basis correspondence

| Record | EOF1–5 energies K² | EOF1–5 explained fractions | Observed-basis energy / Argo |
|---|---|---|---|
| B0 | 0.012167, 0.00832201, 0.0049212, 0.00341114, 0.00291843 | 0.283479, 0.193895, 0.11466, 0.0794765, 0.0679967 | 0.344656 |
| F0 | 0.0134918, 0.00911871, 0.00594357, 0.00487104, 0.00392513 | 0.222198, 0.150178, 0.0978856, 0.0802219, 0.0646436 | 0.341298 |
| D0 | 0.0134658, 0.00917266, 0.00594268, 0.00498227, 0.00445179 | 0.203767, 0.138802, 0.0899254, 0.0753923, 0.067365 | 0.326634 |
| Argo_A | 0.0188873, 0.0153366, 0.0130697, 0.00994718, 0.00788689 | 0.104241, 0.0846439, 0.0721327, 0.0548994, 0.0435285 | 1 |

## Signed source and artificial-boundary heat ledgers

| Signed quantity, J | B0 | F0 | D0 |
|---|---|---|---|
| atmospheric_forcing_J | -1.76422e+22 | -9.55066e+22 | -9.9002e+22 |
| ekman_mean_gradient_J | 2.33767e+22 | 1.86216e+22 | 2.02516e+22 |
| air_sea_damping_J | 4.5215e+19 | 4.75261e+22 | 4.91843e+22 |
| horizontal_diffusion_J | -3067.51 | 153.858 | 9315.04 |
| obduction_damping_J | -6.60025e+21 | 2.22123e+22 | 2.37285e+22 |
| horizontal_advective_flux_J | 1.88717e+21 | -8.16824e+21 | -9.17506e+21 |
| advection_divergence_correction_J | -7.49982e+20 | 6.78085e+21 | 6.72429e+21 |
| incoming_subsurface_heating_J | 0 | 0 | 0 |
| heat_content_change_J | 3.16699e+20 | -8.53391e+21 | -8.28829e+21 |
| heat_budget_residual_J | 6.30395e+07 | 1.86046e+08 | 2.69083e+08 |

| Signed exchange, J | B0 | F0 | D0 |
|---|---|---|---|
| flux_J | 1.88717e+21 | -8.16824e+21 | -9.17506e+21 |
| divergence_J | -7.49982e+20 | 6.78085e+21 | 6.72429e+21 |
| up_A_J | 6.59939e+21 | -2.22157e+22 | -2.3732e+22 |
| down_A_J | 7.34938e+21 | -2.89966e+22 | -3.04563e+22 |
| import_J | -1.02821e+21 | -3.92919e+22 | -4.18016e+22 |
| export_J | -2.91538e+21 | -3.11237e+22 | -3.26266e+22 |
| up_B_J | 6.60025e+21 | -2.22123e+22 | -2.37285e+22 |
| split_quadrature_mismatch_J | -8.53457e+17 | -3.36644e+18 | -3.48458e+18 |
| prescribed_subsurface_incoming_J | 0 | 0 | 0 |
| generalized_vertical_exchange_J | -6.60025e+21 | 2.22123e+22 | 2.37285e+22 |

## Controls and finite response covariance

| Record / group | Local variance K² | Mean local lag1 |
|---|---|---|
| B_control / Global | 0.0603419 | 0.845864 |
| B_control / H_lt50 | 0.120698 | 0.771612 |
| B_control / H_50_150 | 0.065058 | 0.83926 |
| B_control / H_ge150 | 0.0406345 | 0.872313 |
| F_control / Global | 0.0808782 | 0.818578 |
| F_control / H_lt50 | 0.202214 | 0.700778 |
| F_control / H_50_150 | 0.0901088 | 0.807385 |
| F_control / H_ge150 | 0.0419477 | 0.862505 |
| D_control / Global | 0.0910026 | 0.800296 |
| D_control / H_lt50 | 0.237517 | 0.691883 |
| D_control / H_50_150 | 0.102522 | 0.791558 |
| D_control / H_ge150 | 0.0429674 | 0.836428 |
| B0 / Global | 0.0429201 | 0.793537 |
| B0 / H_lt50 | 0.09087 | 0.739248 |
| B0 / H_50_150 | 0.0486892 | 0.795094 |
| B0 / H_ge150 | 0.0217055 | 0.795325 |
| F0 / Global | 0.0607195 | 0.763488 |
| F0 / H_lt50 | 0.161136 | 0.662707 |
| F0 / H_50_150 | 0.0696392 | 0.756476 |
| F0 / H_ge150 | 0.0249819 | 0.794023 |
| D0 / Global | 0.0660846 | 0.739783 |
| D0 / H_lt50 | 0.183764 | 0.648102 |
| D0 / H_50_150 | 0.0757812 | 0.73538 |
| D0 / H_ge150 | 0.026282 | 0.762132 |

| Contrast / group | Reference variance K² | Response variance K² | 2×signed covariance K² | Result K² |
|---|---|---|---|---|
| F0_minus_B0 / Global | 0.0429201 | 0.0335391 | -0.0157397 | 0.0607195 |
| F0_minus_B0 / H_lt50 | 0.09087 | 0.105318 | -0.0350517 | 0.161136 |
| F0_minus_B0 / H_50_150 | 0.0486892 | 0.0398278 | -0.0188778 | 0.0696392 |
| F0_minus_B0 / H_ge150 | 0.0217055 | 0.00823307 | -0.00495663 | 0.0249819 |
| D0_minus_B0 / Global | 0.0429201 | 0.0403184 | -0.017154 | 0.0660846 |
| D0_minus_B0 / H_lt50 | 0.09087 | 0.126818 | -0.0339243 | 0.183764 |
| D0_minus_B0 / H_50_150 | 0.0486892 | 0.047407 | -0.020315 | 0.0757812 |
| D0_minus_B0 / H_ge150 | 0.0217055 | 0.0111687 | -0.00659214 | 0.026282 |
| D0_minus_F0 / Global | 0.0607195 | 0.0106715 | -0.00530647 | 0.0660846 |
| D0_minus_F0 / H_lt50 | 0.161136 | 0.0273577 | -0.00472999 | 0.183764 |
| D0_minus_F0 / H_50_150 | 0.0696392 | 0.0121806 | -0.00603851 | 0.0757812 |
| D0_minus_F0 / H_ge150 | 0.0249819 | 0.00465918 | -0.00335905 | 0.026282 |

## Actual integrated quadratic process allocations

These are cumulative endpoint allocations at the zero reference, in K², not a decomposition of time-averaged variance. The complete temporal-mean-reference and native/common area/volume-normalized allocations remain in the retained JSON.

| Group / process | B0 | F0 | D0 |
|---|---|---|---|
| Global / atmospheric_heating | 0.423555 | 0.767333 | 0.887248 |
| Global / ekman_heating | 0.190851 | 0.176528 | 0.18988 |
| Global / surface_damping | -0.379959 | -0.592597 | -0.637211 |
| Global / horizontal_advection | 0.0205034 | 0.0560327 | 0.0572474 |
| Global / vertical_exchange | -0.19354 | -0.286078 | -0.308771 |
| Global / horizontal_diffusion | -0.0440504 | -0.0829805 | -0.147789 |
| Global / incoming_subsurface_heating | 0 | 0 | 0 |
| Global / numerical_residual | -1.44746e-15 | -1.65901e-15 | -1.48607e-15 |
| H_lt50 / atmospheric_heating | 1.31442 | 3.38768 | 4.01856 |
| H_lt50 / ekman_heating | 0.662325 | 0.768941 | 0.874098 |
| H_lt50 / surface_damping | -1.35778 | -2.91127 | -3.27613 |
| H_lt50 / horizontal_advection | 0.227193 | 0.480583 | 0.484374 |
| H_lt50 / vertical_exchange | -0.649183 | -1.14178 | -1.25078 |
| H_lt50 / horizontal_diffusion | -0.156064 | -0.395869 | -0.651516 |
| H_lt50 / incoming_subsurface_heating | 0 | 0 | 0 |
| H_lt50 / numerical_residual | -1.3364e-14 | -3.91169e-14 | -3.07896e-14 |
| H_50_150 / atmospheric_heating | 0.488473 | 0.878857 | 1.01244 |
| H_50_150 / ekman_heating | 0.199567 | 0.18077 | 0.194774 |
| H_50_150 / surface_damping | -0.446965 | -0.681323 | -0.727774 |
| H_50_150 / horizontal_advection | 0.0211351 | 0.0586953 | 0.0615443 |
| H_50_150 / vertical_exchange | -0.193094 | -0.302022 | -0.328786 |
| H_50_150 / horizontal_diffusion | -0.0486827 | -0.0919496 | -0.166595 |
| H_50_150 / incoming_subsurface_heating | 0 | 0 | 0 |
| H_50_150 / numerical_residual | -1.14646e-15 | -5.25261e-16 | -6.61006e-16 |
| H_ge150 / atmospheric_heating | 0.145567 | 0.167955 | 0.193198 |
| H_ge150 / ekman_heating | 0.114199 | 0.0986554 | 0.0999555 |
| H_ge150 / surface_damping | -0.0865129 | -0.0895918 | -0.0933658 |
| H_ge150 / horizontal_advection | -0.00433451 | 0.00126332 | -0.00230179 |
| H_ge150 / vertical_exchange | -0.143838 | -0.146618 | -0.148476 |
| H_ge150 / horizontal_diffusion | -0.0187995 | -0.0233589 | -0.0398031 |
| H_ge150 / incoming_subsurface_heating | 0 | 0 | 0 |
| H_ge150 / numerical_residual | -9.4281e-16 | -5.88281e-16 | -4.78349e-16 |

## Scientific interpretation and decision (6 December 2026)

**Do not promote F72 as the general future experimental atmospheric reference
under the user's multi-metric, deep-H-prioritized criteria.** Retain annual24 as
the working experimental reference and V02-R as the original accepted numerical/
physical reference. Preserve F72 and F0 as an informative compact historical
alternative, not an independently identified atmosphere-only source. This closes
the prescribed bounded atmospheric-representation investigation; it does not
justify another rank/weight search or stochastic generation.

1. **Useful variance gains are retained, but only partly.** F0 raises aggregate
   local variance 41.4709% over B0 and recovers 76.8393% of D0−B0's gain. It reaches
   33.5117% of Argo A variance, versus B0 23.6880% and D0 36.4727%. Local variance
   increases over 74.50% of common area and becomes closer to Argo over 70.04%.
   Interior gains persist: F0 interior variance is 0.0560646 K², versus
   B0 0.0418872 and D0 0.0601123. This is not merely a boundary-adjacent result.
2. **Persistence and coherence improve modestly, not sufficiently.** Global
   local lag1 falls 0.793537→0.763488, still far above Argo 0.575925. F0 retains
   considerably more spatial excess than D0; North Atlantic 400–800 km correlation
   is 0.725512 versus B0 0.739611, D0 0.668316 and Argo 0.460998. Improvements are
   not uniform at every direction/distance/lag. Global regional lag1 hardly
   changes, 0.925296→0.922122, versus Argo 0.826938.
3. **Observed EOF correspondence worsens relative to B0.** Projected five-pattern
   variance decreases 0.01098597→0.01087894 K², and five-EOF subspace mean cos²
   decreases 0.228599→0.207421. Both are better than D0, but this is not an
   improvement over annual24. A lower leading EOF fraction (28.35%→22.22%) and
   increased absolute higher-mode energies do not establish correct observed
   patterns. Local variance-pattern correlation improves only 0.242935→0.251657.
4. **Shallow local amplitude is improved without aggregate local overshoot, but
   regional coherence creates excess.** Shallow local variance reaches 89.6393%
   of Argo (D0 102.23%); its RMS variability reaches 94.6780%. However, shallow
   *regional-mean* variance reaches **151.6263%** of Argo, worse than D0's 143.2801%
   and B0's 68.3832%. Intermediate regional-mean variance likewise reaches
   113.1879%. Avoiding local-variance overshoot does not satisfy every shallow-H
   variability criterion, nor imply no local geographical overshoot.
5. **The intermediate and especially deep deficits remain.** Intermediate local
   variance increases 43.0279% but reaches only 36.8502% of Argo. Deep local
   variance increases 15.0950% but reaches only **15.6196%** of Argo: an absolute
   improvement of 0.00327644 K², only about 2.05 percentage points of observed
   variance. Deep local lag1 barely changes, 0.795325→0.794023, versus Argo 0.510818.
   Deep regional-mean variance **worsens**, from 21.6409% to 13.9668% of Argo.
   Thus the scientifically prioritized deep-H statistics do not provide a broad
   success despite a positive local-variance difference.
6. **The overall statistical response improvement is partial, not sufficient for
   reference promotion.** The amplitude gains across basins are real and useful;
   the observed-EOF deterioration, regional shallow/intermediate excess, residual
   coherence and nearly unchanged deep persistence are material negative findings.
   The decision is not based on forcing MSE alone, nor on a single favourable
   aggregate statistic. No parameter or numerical threshold is changed to rescue it.

### Response covariance, controls and physical reasoning

For F0−B0, the global exact identity in K² is

`0.0607195142 = 0.0429201301 + 0.0335390887 − 0.0157397046`.

The signed twice-covariance cancels almost half the response variance. In deep H,

`0.0249819037 = 0.0217054630 + 0.0082330747 − 0.0049566341`.

A substantial finite response can therefore coexist with a small variance gain.
D0−F0 similarly adds response variance 0.0106715244 K² globally but has twice-
covariance −0.0053064737 K². These identities are not exact dynamical superposition
or a unique attribution to turbulent, Ekman, circulation or boundary mechanisms.

At the source level the corresponding F72−annual24 combined tendency identity is

`3.49597410e−5 = 1.88930756e−5 + 1.71410408e−5 − 1.07437534e−6 (K/day)²`.

Source and temperature covariances differ in both dimensions and relative
importance; an independent addition of source variances does not predict the
coupled temperature response. All channel and contrast covariance signs are
retained, including covariance with the original incoming-source diagnostic;
that diagnostic does not mean nonzero incoming anomalies were integrated here.

The F72 transport-free control already has aggregate variance only 0.0808782 K²
(44.64% of Argo) and deep variance 0.0419477 K² (26.23%). Its deep variance is only
3.23% above the annual24 control, despite a much larger shallow response. Deep
control lag1 remains 0.862505. The full model further reduces deep variance to
0.0249819 K². These controls show that the deficit is present before transport/
paired exchange, and is compounded in the full configuration. They do not isolate
circulation, paired exchange and artificial boundaries individually.

Actual deep-H F0 cumulative endpoint quadratic allocations are turbulent
+0.167955, Ekman +0.0986554, surface damping −0.0895918, advection +0.00126332,
vertical exchange −0.146618 and diffusion −0.0233589 K². Compare the complete
B0/D0 allocations above, and the zero/temporal-mean reference and area/volume
versions in the retained products. They are state-dependent **endpoint
allocations**, not time-averaged variance production or signed heat content.
The common-volume physical-process product separately records actual J by
basin/H group, including controls; group volumes use the original native-H
observation overlap before aggregating. H groups use footprint-effective H.

F0's full-native turbulent/Ekman energies are −9.55066e22/+1.86216e22 J. The
artificial-boundary signed flux changes B0→F0 from +1.88717e21 to −8.16824e21 J,
a difference of **−1.00554e22 J**. Signed imported/exported anomaly energies change
from −1.02821e21/−2.91538e21 to −3.92919e22/−3.11237e22 J. Export is subtracted
from import; negative exported anomaly energy is not a negative volume flux.
Divergence correction remains separate (+6.78085e21 J for F0). These material
changes preclude attributing the entire F0−B0 response exclusively to local
atmospheric heating. Damping a negative mean anomaly can add signed heat while
still damping anomaly amplitude; physical and quadratic signs are not interchangeable.

### Distributions, native texture and sensitivity

F0 common-support sampled extrema are −2.93764/+2.70957 K, versus B0
−2.14411/+2.44960 and D0 −2.98039/+3.05416 K. The fraction |Theta′|>1 K rises
0.3037%→0.6656%, still far below Argo 3.6550%. Native F0 extrema are
−4.64420 K at 35.125°N, 283.625°E, H=31.3341 m, and +2.98100 K at
43.125°N, 300.625°E, H=40.3163 m; both December 2010 interval endpoints.
Native and mapped-footprint extremes differ. No anomaly clipping or missing-
support removal occurs; these short mapped samples do not establish rare-event
probabilities or certify the original Argo conventions/flagged estimates.

Native neighbour RMS is 0.0351165 K for F0 versus 0.0238251 B0 and 0.0476829 D0;
centred neighbour RMS is 0.0309085/0.0217503/0.0440653 K. Mean neighbour temporal
correlation is 0.994394/0.995404/0.988903. Original distance bins, worst-pair
locations and 2×2 checker diagnostics are retained. More small-scale structure
is not automatically physically realistic structure; numerical refinement and
closure pass without eliminating representation/physics limitations.

Global calendar-removed local variance is B0/F0/D0/Argo
0.0402148/0.0551946/0.0598231/0.163598 K². Excluding the first year gives
0.0453413/0.0627812/0.0678362/0.181744 K²; excluding it and removing the limited
own-window calendar mean gives 0.0417628/0.0555398/0.0594965/0.157698 K².
These sensitivities do not remove the amplitude deficit. Every original region/H,
interior/boundary and lag sensitivity is preserved in the compact products; none
replaces the primary support or estimator.

V04-E's full-record frequency evidence remains relevant context: its deep-H
surface-plus-obduction response retention improves P→F72 from 43.3→79.8%,
61.4→68.2% and 59.3→76.7% in >7-year/interannual/subannual bands. But the five-year
F0 trajectory has no resolved >7-year Fourier bin: the corresponding saved ocean
band is explicitly unresolved, not zero variability. A long-record local slab
response is not validation of five-year ocean dynamics or interdecadal skill.

### Remaining physical limitations and one proposed next question

Zero incoming anomalies remain a self-contained limitation, not evidence that
subsurface variability is physically unimportant. Coarse net exchange omits
unresolved gross cancellation; atmospheric exchange still mixes SST feedback
with prescribed forcing while gamma acts on a fixed-layer anomaly. Fixed
surface-proxy background gradients, absent anomalous geostrophic heat transport,
mean-flow/support/boundary approximations, unresolved processes and observational
mapping/convention/time-sampling limitations remain distinct. This experiment
cannot identify a unique cause for the deeper variance deficit or certify a
particular missing mechanism.

**Recommend a subsequently authorized V04-G observed fixed-layer heat-budget
residual diagnosis**, retaining exact observation/geometry/source conventions and
uncertainty qualifications. Anomalous geostrophic heat transport is a principal
candidate for conditional V04-H assessment, not an established explanation.
Neither is run or authorized here. No V05 stochastic generation, new EOF rank/
weight search, parameter tuning or extra prognostic temperature follows.

## Verification, retained products and publication status

The control and F0 each retain all 61 float64 endpoints across 60 calendar
intervals. All four early/developed half/quarter-day checks pass. The largest
RMS/p99/local difference is 0.000747168/0.00431876/0.00506129 K, below the original
0.005/0.01/0.05 K limits. All 240 independent monthly audits pass; maximum
cellwise increment closure is 3.10862e-15 K and maximum independently integrated
source-energy relative error is 7.09814e-16. Common-mapped quadratic state-update
closure is 2.10942e-15 K. Frozen production execution fingerprints match the
archived production sources for every month and all four reference cases.

Integration/setup/checks/output took 1643.575 seconds (27.39 minutes), peak RSS
1,978,630,144 bytes. Response analysis took 108.998 seconds. Storage before figures
and final receipts was 1,366,930,131 bytes, below the 3 GB cap. Exact final
storage and publication identity belong to the final receipt.

Nine focused tests pass. Repository-wide Ruff lint passes and all 344 Python
files pass formatting checks. The first full Python run reports **552 passed,
one failed**, with the existing Starlette/httpx deprecation warning. The failed
existing data-layout test rejects a pre-existing `data/notes/` directory containing
the original Czaja PDF; this is not a numerical/scientific gate failure or a new
V04-F output. Its original failure log is retained. Moving that existing research
input required the user's specific approval, subsequently granted on 6 December;
no test or acceptance criterion was weakened. The unchanged failed test now passes,
and the full recovery run passes **553 tests** with the same one existing warning.
Original failed-test and pending-decision records remain immutable and are
explicitly superseded by the completion receipts below.

Three inspected figure families are [variance/depth/maps](../runs/scientific_analysis/v04f_f72_historical_forcing/figures/figure_1.png),
[spatial structure/persistence/EOFs](../runs/scientific_analysis/v04f_f72_historical_forcing/figures/figure_2.png),
and [actual allocations/deep covariance](../runs/scientific_analysis/v04f_f72_historical_forcing/figures/figure_3.png);
PDF counterparts are colocated. The plotted full-range variance ratios use a
log display only; saved scientific ratios are not clipped or rescaled.

The [response directory](../runs/scientific_analysis/v04f_f72_historical_forcing/response/)
retains full-precision statistics, distributions, all original pair bins and
directions, conditioned H-bin pairs, EOF energies/projections/subspaces, spatial
maps, three finite response fields, signed source/response covariance, short-record
spectra, roughness/checker diagnostics, actual quadratic allocations and physical
process heat by common-footprint volume. Original per-trajectory signed heat and
artificial import/export ledgers remain separate from quadratic measures.

Implementation: [explicit F72 source/experiment](../src/ssta_model/f72_historical_forcing.py),
[reused-kernel response analysis](../src/ssta_model/analysis/f72_response.py),
[exact document-version accounting](../src/ssta_model/historical_document_versions.py),
[thin command](../experiments/run_v04f_historical_forcing.py),
[focused tests](../tests/test_f72_historical_forcing.py).
The inspected base is accepted commit `136c6cc55a917ded6ddf43c100f534b9034e6367`;
phase source archives identify the actual execution bytes independently of the
subsequent publication commit.

**Prepublication preservation receipt:** the subsequent read-only audit passes
35,492 inherited records and seals 3,416 completed production records, with
zero unexpected scientific mismatches and both exact historical/current document
relationships accounted for. See the [receipt](../runs/scientific_analysis/v04f_f72_historical_forcing/prepublication_preservation_verification.json)
and [production seal](../runs/scientific_analysis/v04f_f72_historical_forcing/production_outputs_integrity.json).
This is the prepublication-stage receipt, not a replacement final seal. The [original blocker receipt](../runs/scientific_analysis/v04f_f72_historical_forcing/software_blocker.json)
records the unchanged notes PDF fingerprint, failing test and proposed recovery.

## Authorized relocation and final completion (6 December 2026)

The user explicitly authorized relocating the existing
`data/notes/MLheat-subduction-updated.pdf` to the permitted
[current raw-data path](../data/raw/notes/MLheat-subduction-updated.pdf). Before
copying, the [original identity receipt](../runs/scientific_analysis/v04f_f72_historical_forcing/notes_relocation_before.json)
recorded its absolute/relative path, filename, 284,308 bytes and SHA-256
`b1d884e5b28f7f457e1a3271dde89dc57e3f7b3b5a05c1aa5f263300880b6255`.
The destination was opened exclusively, without overwriting any existing file.
An independent `shasum -a 256` and full byte comparison both matched before
removing the original. Its metadata was preserved; the old directory was removed
only after confirming it was empty. The [completion receipt](../runs/scientific_analysis/v04f_f72_historical_forcing/notes_relocation_complete.json)
records the unchanged destination fingerprint and exact path relationship.

Reference searches found no active code/configuration dependency or historical
manifest pinning the old PDF path. Historical failed-test, pending-decision and
execution records mentioning it remain unchanged. Maintained research documents
provide the current access link and dated superseding completion account.
No extra path exemption, manifest rewrite, test change or scientific rerun was needed.

The targeted failed test passes; full recovery suite: **553 passed**, one existing
Starlette/httpx warning. Ruff lint and formatting pass for all 344 files.
The final read-only command checks the inherited evidence, exact two historical
document versions/current maintained versions, archived execution sources, sealed
new products, original physical/numerical gates and unchanged globetest state:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  .venv/bin/python experiments/run_v04f_historical_forcing.py verify
```

Final outcomes/counts are in the retained `final_readonly_verification.log`;
`publication_receipt.json` records the exact Git publication commit, storage and
unchanged scientific-output fingerprints. These complete and supersede the
original pending-publication statuses, without altering their historical bytes.
Only intended tracked source, tests, configuration and research documents are
published. The PDF, scientific outputs and all generated receipts remain ignored.
No V04-G, V04-H or V05 execution followed.
