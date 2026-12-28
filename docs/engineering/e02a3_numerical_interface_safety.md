# E02a-3 · Numerical interface safety

**29 December 2026 · Outcome B.** The supported numerical routes below are
qualified for E02a-4. This is not portable runner, restart or benchmark
acceptance. [Live register](engineering_findings.json): 11 corrected and
verified, 3 partial (005–007), 9 open. Only 011–013 changed. The
[original findings](e01_original_findings.json) and A14 conclusions stand.

## Evidence boundary

The clean main checkout, tracking branch and remote agreed at
`567ea08f37d3d24a832a5f0585ae00997c28643f`. Checked [E02a-2](e02a2_case_and_input_qualification.md)
completion (SHA-256 `5844f4aaa17e781f8f0d0dab77d9564d2ad19224619b2eaddc65470c84b0eb90`),
manifest, transitions, originals and [push 52397209656](https://github.com/PrKrD/ssta-model/actions/runs/52397209656):
1,001 passed / 15 skipped on each Python, frontend 77 passed, build and
style checks successful. Starting register: 8/3/12 of 23. The local
`runs/e02a3/` declaration, predecessor copies, reviewed E01a replay and
independent probe preceded corrections. Compare audit-before/after,
probe-before/final and before/final-valid there. Transitions bind old
and new bytes; integrity binds staged tree and evidence; completion binds
publication and CI separately to avoid self-reference. No historical run.

## Paths and contracts

- [Masked transport](../../src/ssta_model/physics/masked_advection.py)
  packs row-major core indices from the full thermal field. Core-only-v1
  is historical; wet-pairs-v2 uses explicit wet connectivity, including
  geometric connections with zero flow. Neither is silently converted.
  NumPy and [C](../../src/ssta_model/physics/muscl_kernel.c) receive the
  same ordered cells, oriented faces, open donors and reconstruction
  neighbors. The [shared step](../../src/ssta_model/physics/advection.py)
  validates, gathers, advances and scatters; weighted transport shares it.
  Rectangular explicit, implicit and MUSCL transport validate independently.
- [B runner](../../src/ssta_model/fixed_layer_baseline.py) declares paired
  B0 (zero anomaly donor), B1 (prescribed) or matched thermal control.
  D/L-style donor and convergence adapters retain their source policies.
  E3 independently derives exchange; E02a-2 checks prepared case inputs.
  Neither alone proved the effective solver diagonal at a generic call.
  [Higher-order admission](../../src/ssta_model/core/higher_order_coupling.py)
  checks before splitting, including reused systems. An unspecified call
  with a graph must prove pairing; without one it must pass control checks.
  Explicit isolated thermal, mock and manufactured transport tests are not
  a way to admit a physical paired case.
- [Combined preview](../../src/ssta_model/core/preview.py) checks declared
  pairs before refined backward-Euler coupling; interactive and analysis
  adapters supply the selected faces. Paired transport verification checks
  the same invariant. Standalone simulation, pure transport and intentionally
  unpaired sensitivities do not acquire a replacement term. Raw RHS, generic
  split primitives, independent regional research schemes and old display
  products are not alternative qualified case admission routes.

## ENG-011 · The returned field is the result

On a closed 2 × 4 unit-volume ring, unit transport and 0.1 s, the E01
pulse became [0.905, 0.095, 0, 0] K. Both packed and returned float64
changes were 2.7755575615628914e−17 K m³. The independent displaced pulse
showed the same ledger even for the following wrong returned changes:

| Input | Before | Now |
|---|---|---|
| integer / Boolean | −1 / +1 K m³ | reject |
| float32 | −2.9802322387695312e−8 K m³ | reject |
| complex | cast with warning, imaginary part not represented | reject |
| transpose (4,2) / reshape (1,8) | accepted by size | reject |
| C, strided, Fortran, read-only float64 | correct | identical, caller untouched |
| active NaN/Inf | rejected | rejected |
| inactive NaN / thermal-only fringe | preserved by transport | preserved |

A C-order ravel of a strided or Fortran view can detach. The old default
copy was already C-order in these probes; the demonstrated losses were
dtype and indexing errors, not a proven layout failure. Require native
float64 ndarray, exact shape and finite required support before dispatch.
Scatter into owned C storage via flat indexing. A bare square array cannot
prove its geographical orientation; labels belong at input admission.

Tests compare each packed increment and unpacked cell, independently sum
ΔC = Σ Vᵢ ΔTᵢ and reconstruct open-stage integrals. Residual = ΔC +
integrated outward tracer flux − integrated T D (K m³); multiply by ρcₚ
for J. Closed terms vanish. This checks the actual return without a second
full diagnostic scan per substep.

## ENG-012 · Matching totals do not establish spatial identity

E01 moved 10⁻⁶ s⁻¹ from the divergent cell to its neighbor: after 43,200 s
the first two anomalies changed from [0.95771339, 0.99909647] to
[1, 0.95861692] K. Both relative budgets passed (1.11e−15, 1.13e−16).
With unequal H and nonuniform anomalies the independent middle pair was
[1.05138468, 1.19683294] versus [1.09812325, 1.14794803] K (8.85e−15
versus 1.04e−14). The 100 m³/s diagonal contribution moved intact.
Both wrong assignments now fail before transport; correct results match.

[Pair verification](../../src/ssta_model/physics/paired_exchange.py)
uses signed outward D = Σ F (left plus, right minus), upward max(D,0),
downward max(−D,0), all m³/s. Incoming λ = upward/(area H) in s⁻¹
gives λ(Tᵦ−T); outgoing water carries local heat without a second
concentration sink. Preserve donor coverage and incoming-transport weighting.
Unsupported diagnostic cells are not physical zeros; the applied rate is
zero off support. Compare raw faces when supplied, construction and packed
graph identities, indices, support, volumes, axis order, pole mapping,
diagnostics and actual embedded rates, not just array dimensions.

For one reduced temperature with mass M = Σ V (m³), the coefficient
is Σ Vλ, hence effective rate Σ Vλ/M. The 100 m³/s test uses M = 10⁸
or 3.7 × 10⁸ m³ (cap). With zero donor and initial 1 K, z = 100 Δt/M,
θ = (1−z/2)/(1+z/2); the scaled CN diagonal is (M/Δt+50)/area².
For midpoint m, heat = −ρcₚ Δt 100 m J and signed quadratic change
= −Δt 100 m² K² m³. Both and the local solution are tested. Matching
donor gives zero change. [Stepper](../../src/ssta_model/core/diffusion.py)
checks construction signatures, reduced sparse coefficients and cached
matrix/factor identity at admission, not inside every substep. No concurrent
mutation, forged private cache metadata or retrospective factor attestation.

## ENG-013 · Only available inflows can extend bounds

The E01 injected +0.1 K excess failed with dummy outflow 0 but passed with
1 K (relative residual 2.78e−17). Independent conservative upper and lower
faults passed with unused extremes ±10; both now fail. No valid trajectory
changed verdict. Controls must still satisfy data validation.

Start with the initial core range. Accumulate only earlier and currently
sampled inflows because earlier water can persist. Packed outward < 0;
rectangular west/north positive, east/south negative. Exclude cyclic seams,
zero and outgoing faces (interior trace). Explicit samples the beginning,
implicit the end; SSPRK2 checks Euler one before sampling the end, then
Euler two and the convex combination. Monthly interpolation is unchanged.
Use the existing 2e−11 K allowance, never clip or bound forced thermal
evolution this way.

## Qualification matrix and limits

| Positive controls | Negative controls |
|---|---|
| Both graphs × NumPy/C, closed pulse, coastal interruption, fringe, open signed ledger | dtype, support, shape and nonfinite failures before RHS |
| Plain/cap CN, matched and zero donor, thermal control, isolated damping | rolled, reversed, outgoing, missing or off-core rates; foreign equal-divergence graph; ordering, area, H, volume, mask, stale matrix/factor |
| Mixed, single-direction, cyclic, zero and closed flow; multisubstep and monthly inflow | both Euler stages, both signs, future buffer, unused outflow mutation, malformed controls |

All 24 frozen valid comparisons matched exactly within backend and policy.
A02b trace equality and 8ε scaled RHS/step checks apply across backends;
no new relaxation of CFL, limiter, solver or budget tests. Local Python
3.11.6, NumPy 1.26.4, SciPy 1.17.1; separate arm64 Apple clang 14.0.3
build, `-O2 -fno-fast-math -ffp-contract=off -dynamiclib -fPIC`, unchanged
C SHA-256 `92f26c7d891a7881a17b601fad6ba424808d1da49f3efbd80702be5cf4ae4226`.

**E02a3-OBS-01 (manufactured cancellation).** Multiplying through λ gave
408.97499999999997 rather than transport-first 408.975 W/m². Both versions
rejected a 0.00390625 J residual against the 1 J floor despite unchanged
state (opposing terms about 1.77e13 J). Production donor arithmetic gave
zero residual in both geometries. This is sensitivity to fixture rounding,
not evidence of changed physics. Other initial failures concerned isolated
intent, error wording and a fault too small after subdivision. Logs retained;
no tolerance waiver.

The B seal and 14 retained initial/endpoint files checked: both hemispheres,
float64, 141 × 720 spatially, February 2008 and January 2013 samples for
control/B0/B1. Together with float64 initialization and case checks this
narrows exposure but cannot establish every intermediate dtype, thermal
diagonal or stage envelope. Historical dummy controls could weaken detection;
no actual hidden overshoot or displaced B/L exchange established. No native
replay, writer or restart certification. Preserve fixed H and historical
γ = 16.072239642825945 W m⁻² K⁻¹ through V04-R; 16 is future V05 only.

Reproduce with `python -m pytest -ra tests/test_numerical_interfaces.py`
([fixtures](../../tests/test_numerical_interfaces.py)), then
`python -m pytest -ra`, `ruff check .` and `ruff format --check .`.
See local completion for exact counts, skips, warning and push evidence.
Reopen on any failed control, newly supported route or contradictory
historical evidence. E02a-4 is next, not initiated.
