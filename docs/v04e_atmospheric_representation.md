# V04-E — Atmospheric forcing representation and frequency-dependent variability

## Scope and predeclared assessment

This bounded offline study retains annual24 as the experimental reference, all ocean physics and numerical policies, and all preceding acceptance decisions. It performs no ocean integration, synthetic generation, stochastic fit, pressure EOF recalculation or physical adjustment. Raw ERA5 turbulent exchange includes SST-dependent feedback; neither unreconstructed heating nor its EOF representation uniquely identifies atmosphere-only forcing.

The definition is [the V04-E configuration](../configs/v04e_atmospheric_representation.toml). Before processing, preflight recorded the prescribed ranks, comparison criteria, 15–45 minute processing estimate, 3.5 GB peak-memory estimate and 350 MB output cap. Comparisons prioritize physically weighted amplitude, regional/H structure, signed covariance, temporal and frequency structure, and fold stability. Argo temperature agreement is not used to select ranks or weights.

Per hemisphere, P has 24 existing pressure modes; PR adds 12, 24 or 48 joint residual modes (total 36, 48 or 72); F uses 24, 36, 48 or 72 joint forcing modes without pressure conditioning. F48 also has one heat-flux-norm sensitivity. No additional rank search is permitted.

## Sources, physical preparation and units

The January 1979–October 2026 record has 574 consecutive monthly samples. Original downward-positive ERA5 mean-rate latent/sensible fluxes (W m⁻²) and eastward/northward stresses (N m⁻²), saved monthly climatologies, native wet-gradient Ekman transform, masks, physical-area aggregation and fixed-H scaling are reused. The source manifest identifies exact files, hashes and conventions. The original annual24 maps and pressure histories remain unchanged.

Primary EOF loss per hemisphere is Σ(A/ΣA)[(turbulent error)²+(Ekman error)²] in (K/day)². Both channels have equal unit weight. There is no local or channel variance standardization. Thus identical heat-flux errors are more important in shallow H through 86400/(ρcₚH). The F48 sensitivity uses the analogous W² m⁻⁴ norm, weighting heat exchange rather than its depth-dependent tendency. Its inverse weighting restores physical units; it is not an Argo-tuned alternative.

All target fields preserve the original shared-polar thermal degree of freedom and native/coarse heat-rate identity. Only the illustrative polar slab response uses H_cap=ΣAH/ΣA and λ_cap=ΣAHλ/ΣAH; original physical H and geometry remain unchanged.

## Training isolation and interpretation

The original five contiguous validation blocks contain 120, 120, 120, 108 and 106 months. Each fold estimates target calendar climatologies and joint spatial EOFs from training months only. Exact temporal Gram eigendecomposition avoids approximate spatial SVD and a duplicate disk forcing cube. Weighted orthogonality, direct Gram probes and independent direct-time versus low-rank FFT reconstructions are checked.

Original fold pressure coefficient maps were not retained. The identical intercept-free projection is recovered from retained training-only pressure designs and independently checked against the original V03-B held-out MSE maps. That historical check uses the original pre-cap polar statistical fields only in RAM; the primary assessment uses the unchanged physical polar projection. No original error map or execution source is rewritten.

Training EOF covariance removes the training temporal mean. No mean pattern/intercept is restored and no held-out period is recentered for MSE. Training and omitted mean norms are retained explicitly. PR residuals use the corresponding unchanged pressure fit. PR/F coefficients are projections of **observed held-out heating** onto training spatial bases. They measure spatial representation capacity/generalization, not improved pressure forecasting skill.

Native computational-grid diagnostics and original O02 physical-volume aggregated footprint diagnostics are distinct. All variance estimators are population-normalized local temporal variances; regional-mean variance is reported separately. Original distance/direction pairs and finite support are reused. Component variances retain actual signed turbulent–Ekman covariance; reconstruction/residual covariance and lagged pressure/residual coordinate relationships are not assumed zero.

The 2008-02–2013-01 overlap is checked against V04-D's exact target and pressure statistics. The unchanged V04-B incoming source exists for those 60 months only; its covariance is evaluated on that overlap, without extending subsurface observations or filling other historical dates with zeros.

## Frequency and thermal-response conventions

The full contiguous 574-month series uses a one-sided boxcar periodogram at 12 samples/year, removing only the local temporal mean, with no linear detrend. Spectral densities integrate to population variance. Local spectra are area-averaged after quadratic products; regional-mean spectra aggregate complex amplitudes first. Signed turbulent/Ekman and pressure/unresolved real cross power are retained.

Fixed bands are 0<f<1/7 cycles/year, 1/7≤f≤1 and 1<f≤6. The 47.833-year record provides only six Fourier bins in the longest band: sampling uncertainty, leakage and nonstationarity prevent robust interdecadal conclusions. Monthly sampling excludes submonthly variance. Disconnected held-out blocks are never concatenated for spectra.

For tendency in K/day, r_s=86400γ/(ρcₚH) day⁻¹, ω=2πf/365.25 day⁻¹, and G=(r_s+iω)⁻¹ days; the second approximation adds 86400λ. Multiplication of tendency density [(K/day)² per cycles/year] by |G|² [day²] gives K² per cycles/year. These local continuous sinusoidal responses exclude advection, diffusion, artificial boundaries and nonzero subsurface covariance. They are not predictions of D0/D1 variance or reasons to tune H or γ.

## Saved dynamical evidence

The existing B0, B1, D0, D1 and both matched controls are reused over identical 60 post-initialization endpoints. For δ_atm=D0−B0, δ_sub,B=B1−B0 and δ_sub,D=D1−D0, Var(reference+δ)=Var(reference)+Var(δ)+2Cov(reference,δ) is checked explicitly. The actual δ_sub,D−δ_sub,B field distinguishes response-field changes from covariance-driven variance interaction. Exact superposition is not assumed because the transport limiter is nonlinear.

Saved actual integrated physical and finite-interval quadratic allocations are reused by reference. They are not snapshot tendencies or decompositions of time-averaged variance. Five-year trajectory spectra resolve only subannual and roughly 1–5 year variability; an empty >7-year band means unresolved, not absent variability.

## Execution and preservation

The first preparation attempt stopped before any EOF fit because sparse paired indexing was used where a rectangular footprint operator was required. The original failed log and archived sources are preserved. Recovery corrects only that indexing and repeats the incomplete transient preparation; no completed scientific product is overwritten.

All products are under [the ignored V04-E analysis directory](../runs/scientific_analysis/v04e_atmospheric_representation/). Historical forcing fields remain transient in memory; there is no disk forcing cube. Compact factors, comparisons, source fingerprints, spectra and at most one recommended candidate basis are retained. Three figure families cover efficiency/spatial structure, frequency/thermal response, and saved dynamical limitations.

## Results and recommendation

**Recommend direct joint F72 in the primary tendency norm for one separately authorized historical controlled comparison.** Retain annual24 as the working reference. F72 is a historical spatial representation, not an accepted atmosphere-only forcing definition, a pressure forecast, a stochastic generator or a default replacement. No integration has been run or queued.

The lower-dimensional options improve amplitude but have important structural tradeoffs. F24 increases deep-H combined held-out MSE by 8.1% and deep-H Ekman MSE by 67.7%. F36/F48 still increase deep-H Ekman MSE by 32.1%/16.9%, and their deep-H interannual surface-plus-obduction response retention falls below P. PR12 preserves the pressure reconstruction and improves component MSE, but slightly worsens several intermediate-distance spatial correlations. This rules out selecting it from aggregate error alone.

F72 is the lowest tested primary-norm direct rank that combines consistent basin correlation improvement with substantially recovered frequency power and approximately preserved deep-H Ekman accuracy. At equal 72 modes per hemisphere, it also has lower aggregate error and closer spatial/frequency structure than PR48. This is a qualified comparative judgement under the predeclared criteria, not a newly invented numerical acceptance threshold.

### Representation efficiency

Native computational-grid results; mode counts are **per hemisphere** (double for the full model). Held-out MSE is the month-count-weighted average of five separate block errors. These are capacity errors for PR/F, not fair pressure-prediction skill comparisons. Full-record variance is local population variance, not pooled space–time variance.

| Representation | Modes/hemi | Full combined local variance retained | Held-out combined MSE [(K/day)²] | MSE / P |
|---|---:|---:|---:|---:|
| P | 24 | 37.25% | 4.147936e-05 | 1.000 |
| PR12 | 36 | 58.87% | 2.945093e-05 | 0.710 |
| PR24 | 48 | 67.64% | 2.472479e-05 | 0.596 |
| PR48 | 72 | 76.85% | 2.04031e-05 | 0.492 |
| F24 | 24 | 61.13% | 2.637139e-05 | 0.636 |
| F36 | 36 | 68.67% | 2.282389e-05 | 0.550 |
| F48 | 48 | 73.48% | 2.069211e-05 | 0.499 |
| F72 | 72 | 79.66% | 1.828466e-05 | 0.441 |
| F48_flux | 48 | 68.42% | 2.454784e-05 | 0.592 |

F72 reduces combined held-out MSE by 55.92%; the five fold reductions are 60.2%, 58.6%, 53.9%, 55.6% and 51.3%. No fold is hidden. However, deep-H Ekman MSE is **1.2% higher overall**, with fold ratios 1.083, 1.018, 0.983, 0.979 and 0.994. The first-block deterioration is a remaining limitation.

| Region/H bin | P retained | F72 retained | F72 held-out combined MSE / P |
|---|---:|---:|---:|
| H_lt50 | 30.09% | 80.89% | 0.377 |
| H_50_150 | 38.91% | 79.36% | 0.458 |
| H_ge150 | 59.45% | 76.00% | 0.781 |
| North Atlantic | 43.33% | 84.00% | 0.399 |
| North Pacific | 40.65% | 80.80% | 0.447 |
| South Atlantic | 40.35% | 77.43% | 0.500 |
| Southern Indian Ocean | 34.14% | 77.11% | 0.453 |

The F48 heat-flux norm retains 68.42% of native combined tendency variance, versus 73.48% for primary F48. It improves deep-H retention (79.21% versus 69.82%) and deep-H combined held-out error (0.599 versus 0.856 of P), but reduces shallow-H retention (56.68% versus 74.37%). This demonstrates the physical H weighting tradeoff. It is one prescribed sensitivity, not a rank or weight optimization; no Argo statistics enter this choice.

### Common-footprint amplitude, persistence and spatial structure

The full 574-month combined target has mean local variance 4.3955461e−5 (K/day)², regional-mean variance 4.4649611e−7 (K/day)² and leading EOF fraction 6.61%.

| Full-record common footprints | P | PR12 | F36 | F72 | Target |
|---|---:|---:|---:|---:|
| Local variance [(K/day)²] | 1.827141e-05 | 2.766641e-05 | 3.182355e-05 | 3.622214e-05 | 4.395546e-05 |
| Regional-mean variance [(K/day)²] | 8.296893e-08 | 3.761013e-07 | 4.090166e-07 | 4.349308e-07 | 4.464961e-07 |
| Mean local lag-1 correlation | 0.0805 | 0.0713 | 0.0630 | 0.0796 | 0.0765 |
| Regional-mean lag-1 correlation | 0.2494 | 0.6582 | 0.6525 | 0.6489 | 0.6126 |
| Leading EOF fraction | 0.1209 | 0.1026 | 0.0902 | 0.0799 | 0.0661 |

Long-record regional persistence differs substantially from the 2008–2013 statistics: no detrending or experiment-period recentering is used. Period dependence and possible nonstationarity are material qualifications, not evidence of robust interdecadal memory.

Example combined forcing correlations for the original 400–800 km, all-direction primary pairs:

| Basin | Target | P | PR12 | F72 |
|---|---:|---:|---:|---:|
| North Atlantic | 0.6444 | 0.7477 | 0.7493 | 0.7304 |
| North Pacific | 0.6664 | 0.8085 | 0.8209 | 0.7748 |
| South Atlantic | 0.6380 | 0.7993 | 0.8065 | 0.7635 |
| Southern Indian Ocean | 0.6408 | 0.8238 | 0.8261 | 0.7722 |

The first five absolute combined EOF energies [(K/day)²] are P: 2.20930e−6, 1.88069e−6, 1.43609e−6, 1.30326e−6, 9.44429e−7; F72: 2.89382e−6, 2.65549e−6, 1.99725e−6, 1.65227e−6, 1.37087e−6; target: 2.90535e−6, 2.66243e−6, 2.00991e−6, 1.66281e−6, 1.37945e−6. Their five-mode fractions are 42.55%, 29.18% and 24.16%.

F72 reduces, but does not remove, excess coherence. The same short-distance and zonal/meridional bins, interior and boundary scopes, and every held-out block are retained in the compact JSON products. The residual remains geographically structured; greater retained variance is not equivalent to full spatial fidelity.

### Signed covariance and exact overlap

Full common-footprint turbulent–Ekman covariance is +8.7488512e−7 (K/day)² in the target, +8.6521428e−7 in P and +7.6623495e−7 in F72. P already captures this particular covariance closely; F72 does not improve every statistic. Component variances are never added without the signed twice-covariance term.

| 2008-02–2013-01 combined source | Local variance [(K/day)²] | Mean local lag-1 | Covariance with unchanged incoming source [(K/day)²] |
|---|---:|---:|---:|
| P | 1.8893076e-05 | 0.0613 | +7.8625012e-08 |
| F72 | 3.4959741e-05 | 0.0255 | -4.0595015e-07 |
| Target | 4.280607e-05 | 0.0302 | -1.221468e-06 |

The original target and P overlap statistics reproduce V04-D. The combined area-weighted signed source means over these 60 months are −1.07419e−5 K/day for P, −5.22987e−4 for F72 and −5.37248e−4 for the target. This substantial finite-window offset is retained, not removed by experiment-period recalibration; full-record mean removal in the spectral estimator must not be mistaken for a modified production forcing. The target’s negative incoming-source covariance remains substantially underrepresented even by F72. All reconstruction/residual covariance terms and pressure/residual coordinate covariances at lags 0, 1, 3, 6 and 12 months are retained. Training regression orthogonality is not independence across frequencies, lags or held-out dates. The largest training-mean squared joint norm is 9.59e−38 (K/day)² across primary F/PR fits; maximum-rank omitted-mean norms are at most 3.43e−38 (K/day)². The heat-flux-norm counterparts are at most 8.63e−31 and 2.52e−31 W² m⁻⁴. These are numerical-zero training means, not discarded material offsets.

### Frequency-dependent loss and thermal response

| Native combined forcing | Long >7 yr retained P / F72 | Interannual 1–7 yr P / F72 | Subannual P / F72 |
|---|---:|---:|---:|
| Global | 21.9% / 87.7% | 38.2% / 75.4% | 38.1% / 80.1% |
| H_lt50 | 14.7% / 90.8% | 30.5% / 78.3% | 31.2% / 80.7% |
| H_50_150 | 24.6% / 86.6% | 40.4% / 74.4% | 39.5% / 80.0% |
| H_ge150 | 43.7% / 77.5% | 58.0% / 70.0% | 60.6% / 77.3% |
| North Atlantic | 23.8% / 91.9% | 46.1% / 81.0% | 44.0% / 84.1% |
| North Pacific | 30.2% / 85.7% | 42.1% / 77.6% | 41.0% / 81.2% |
| South Atlantic | 19.3% / 87.8% | 40.1% / 70.0% | 41.9% / 78.2% |
| Southern Indian Ocean | 20.0% / 84.5% | 34.2% / 69.4% | 35.1% / 78.4% |

For deep H, illustrative **surface-plus-obduction** response retention rises from P’s 43.3%, 61.4%, 59.3% to F72’s 79.8%, 68.2%, 76.7% in those three bands. Global corresponding ratios rise from 30.3%, 45.8%, 38.0% to 85.1%, 73.6%, 78.2%. Thus the unresolved forcing includes power at frequencies to which deep layers can respond; it is not exclusively rapidly varying noise that thermal inertia must eliminate. These ratios are descriptive full-record spectral allocations, not held-out forecasts or complete-model temperature predictions.

Target Global forcing band shares are 5.1%, 17.1%, 77.8%; the corresponding local surface-plus-obduction response shares are 46.3%, 42.1%, 11.6%.
Target H_ge150 forcing band shares are 4.1%, 17.9%, 78.0%; the corresponding local surface-plus-obduction response shares are 64.3%, 30.7%, 5.0%.

Six long-band bins are insufficient for robust interdecadal inference. The complete signed cross spectra, local versus regional spectra, surface-only and surface-plus-obduction responses and P/unresolved covariance are in the NetCDF product. Parseval agrees with independently computed native moments within 5.43e−20 (K/day)²; direct-time versus factor-FFT density checks differ by at most 3.80e−19.

## Remaining saved ocean-response limitations

No new dynamical run is used in this section. Table variances use the original 60 post-initialization common endpoints; regional means are formed before variance.

| Existing trajectory | Global mean local variance K² | Global regional-mean variance K² | Deep-H mean local variance K² |
|---|---:|---:|---:|
| B0 | 0.04292013 | 0.00059819 | 0.02170546 |
| B1 | 0.05346914 | 0.00062029 | 0.03850646 |
| D0 | 0.06608456 | 0.00083084 | 0.02628204 |
| D1 | 0.07323661 | 0.00094485 | 0.03884566 |
| B_control | 0.06034188 | 0.00067370 | 0.04063451 |
| D_control | 0.09100258 | 0.00150848 | 0.04296741 |

The saved D1 deep-H variance remains only 24.29% of the original Argo reference; D1’s deep-H gain over B1 is under 1%, despite its large global gain. V04-D also found poorer observed-EOF alignment/projected variance, and remaining persistence/coherence excess. Improving raw forcing representation does not establish improved ocean realism. Controls demonstrate variability before the combined influence of transport, paired exchange and associated external boundary treatment; they do not isolate these individually.

| Global variance identity K² | Reference variance | Increment variance | 2×signed covariance | Resulting variance |
|---|---:|---:|---:|---:|
| D0_minus_B0 | 0.04292013 | 0.04031845 | -0.01715401 | 0.06608456 |
| B1_minus_B0 | 0.04292013 | 0.00833040 | +0.00221861 | 0.05346914 |
| D1_minus_D0 | 0.06608456 | 0.00833459 | -0.00118254 | 0.07323661 |

The two subsurface response fields differ by RMS **0.0014653 K**, 1.44% of the B response RMS; mean local correlation is 0.996155. Their maximum local difference is **0.056849 K**, so exact superposition is not claimed. The global variance interaction is -0.00339696 K²: only +0.00000419 comes from the change in response variance, versus -0.00340115 from twice the reference/response covariance change. It is overwhelmingly a covariance interaction, not disappearance of the subsurface response.

Deep-H response-field RMS difference is 0.0012264 K (0.93% relative), with maximum local difference 0.031687 K. Its variance interaction is -0.00423738 K², of which -0.00422554 is twice-covariance change. Neither a larger source variance nor independent addition of source effects predicts the coupled result.

The preserved deep-H cumulative endpoint quadratic allocations (K²) illustrate changed reinforcement and losses, without decomposing time-averaged variance:

| Actual saved allocation | B0 | B1 | D0 | D1 |
|---|---:|---:|---:|---:|
| atmospheric_heating | +0.145567 | +0.141241 | +0.193198 | +0.153732 |
| ekman_heating | +0.114199 | +0.107184 | +0.099955 | +0.092807 |
| surface_damping | -0.086513 | -0.147829 | -0.093366 | -0.141155 |
| horizontal_advection | -0.004335 | +0.025936 | -0.002302 | +0.026993 |
| vertical_exchange | -0.143838 | -0.354445 | -0.148476 | -0.323733 |
| horizontal_diffusion | -0.018800 | -0.080070 | -0.039803 | -0.092000 |
| incoming_subsurface_heating | +0.000000 | +0.329528 | +0.000000 | +0.301202 |

Incoming-source reinforcement and exchange/diffusion losses are comparable in deep H; atmospheric upgrading changes their allocations through the changed state. These sampled finite-interval products retain their V03-C qualifications. They do not establish a unique cause for the deep-H deficit. The 15-year mapped observations, fixed-layer/SST mismatch, partial prescribed-source coverage, correlated atmospheric/subsurface variability, horizontal transport and boundary representation remain distinct limitations.

The original signed physical ledgers are referenced unchanged. Across B0/B1, turbulent and Ekman energies are −1.76422e22/+2.33767e22 J; across D0/D1 they are −9.90020e22/+2.02516e22 J. Incoming subsurface energy in both B1/D1 is −8.19868e21 J. Signed integrated horizontal artificial-boundary flux is +1.88717e21/+2.79994e21/−9.17506e21/−8.26636e21 J for B0/B1/D0/D1, with the separately retained divergence corrections. Diffusion has near-zero global signed heat input while materially redistributing quadratic anomaly. Signed heat and quadratic measures are different quantities; original numerical/physical acceptance records remain authoritative.

## Retained products, verification and next action

Successful offline processing took **1294.630 s (21.58 min)** including analyst review, with 1153.682 s before selection. Measured peak RSS was **2,545,696,768 bytes** (2.55 GB), below the 3.5 GB estimate. The separate failed initial transient-preparation attempt is retained and excluded from that successful-attempt runtime. No dynamical runtime occurred.

The only materialized new physical basis is F72: separate turbulent/Ekman flux coefficients on original active cells and 574 historical coordinates for each hemisphere. Coordinates have K/day units and coefficients W m⁻² per coordinate unit; this is an explicit scientific basis, not a modified production runtime/default. Original geometry and all pressure products are referenced. Compact all-rank temporal factors/statistics are retained, not full reconstructed cubes.

Three figure families are [efficiency and spatial covariance](../runs/scientific_analysis/v04e_atmospheric_representation/figures/figure_1.png), [frequency-dependent losses and illustrative response](../runs/scientific_analysis/v04e_atmospheric_representation/figures/figure_2_display_revision_1.png), and [saved dynamical limitations](../runs/scientific_analysis/v04e_atmospheric_representation/figures/figure_3.png); PDF versions are colocated. Exact sources and results are identified by the execution archives, input manifest, acceptance record and integrity seal.

Verification: 548 Python tests pass, including nine focused training-isolation, weighting/reconstruction, units, signed-covariance, spectral normalization, transfer-function and missing-support tests. Ruff lint and formatting pass across 339 files. The one existing Starlette/httpx deprecation warning is retained. Independent physical-basis checks include weighted orthogonality, finite coefficients/coordinates, unchanged polar constraint and agreement with the saved historical temporal factors.

Read-only preservation verifies the flattened historical evidence chain, all V04-E sealed records and every archived execution source without rewriting any historical fingerprint. This includes the original protected experiments, numerical evidence, inputs and observational references. The original O01-T source-convention qualification, flagged mapped estimate and V04-B partial-coverage/fallback qualifications are retained; none is reprocessed. Globetest HEAD, status and its existing ignore-file modification must match preflight. Final record counts, exact storage and publication commit are in the final verification log and post-commit receipt.

**One next action only:** if separately authorized, compare F72 against B0 and D0 over February 2008–January 2013, from zero, with a fresh F72 matched boundary control, zero incoming subsurface anomaly and otherwise identical physics/numerics. This isolates the atmospheric representation against both pressure and unreconstructed references. It tests whether the improved forcing representation improves variance and spatial structure without assuming that it must. Do not begin it here; do not proceed automatically to V05.

The final family-2 log display omits only the numerically zero Nyquist bin constrained by calendar-month anomaly subtraction. All bins remain in the scientific PSDs and normalization. The original render and a separate display-revision ledger are preserved; no scientific result was regenerated.
