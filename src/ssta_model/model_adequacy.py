"""Evidence synthesis and analytical local-memory bounds, never ocean integration."""

import re
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum

OUT = "runs/scientific_analysis/v04k_model_adequacy"


def local_window_factors(rate, duration):
    """Continuous local OU illustrative expected demeaned variance / stationary variance.

    Unit white driving is an analytical illustration, not retained coloured forcing
    or a coupled-model equilibrium prediction. duration in seconds, rate in s^-1.
    """
    x = np.asarray(rate, float) * duration
    if np.any(~np.isfinite(x)) or np.any(x <= 0):
        raise ValueError("Positive finite rate-duration product required")
    # Both closed forms suffer cancellation near zero: use the common leading
    # expansion only below 1e-4; zero-initial and stationary differ at x^2.
    safe = np.maximum(x, 1e-4)
    u = -np.expm1(-safe)
    stationary = 1 - 2 * (safe - u) / safe**2
    zero = 1 + np.expm1(-2 * safe) / (2 * safe) - (2 * (safe - u) - u**2) / safe**2
    stationary = np.where(x < 1e-4, x / 3 - x * x / 12, stationary)
    zero = np.where(x < 1e-4, x / 3 - x * x / 6, zero)
    return {
        "initial_amplitude_fraction": np.exp(-x),
        "stationary_demeaned_fraction": stationary,
        "zero_initialized_demeaned_fraction": zero,
    }


# Each row encodes question, actual change/comparison, finding, caveat and decision.
LINEAGE = [
    (
        "h_sensitivity",
        "Does fixed-H interpolation matter?",
        "Containing-cell B versus bilinear C; same diffusion and observed Jan1979 initialization,573 intervals",
        "Small hemispheric ERA5 changes; local redistribution and slightly larger Labrador variability",
        "Diffusion-only legacy SST proxy; not present transport/Argo target sensitivity",
        "Historical diagnostic; bilinear H retained",
    ),
    (
        "s01_transport_tendencies",
        "What transport terms are represented?",
        "Offline native transport/tendency diagnosis",
        "Separates geostrophic/Ekman transport and pumping",
        "Native diagnostic exchange differs from coarse paired exchange",
        "Diagnostic",
    ),
    (
        "s02_historical_transport",
        "Can historical transport integrate?",
        "Historical transport candidate versus boundary controls",
        "Original candidate and numerical limits retained",
        "Legacy boundary/numerical policy, not current validation",
        "Historical evidence only",
    ),
    (
        "s03_historical_transport_audit",
        "Why did early transport fail?",
        "Conservative and numerical source audit",
        "Identified transport/boundary representation limitations",
        "Not a calibrated physical circulation",
        "Diagnostic",
    ),
    (
        "s04_blended_advection",
        "Do empirical transport blends help?",
        "Scaled tracer RHS on fixed volume transport",
        "Empirical changes do not preserve full single-tracer closure",
        "Not mass-consistent replacement physics",
        "Not retained reference",
    ),
    (
        "s05_boundary_consistency",
        "Can consistent boundaries pass gates?",
        "Matched boundary preflight",
        "Local numerical gate rejected full integration",
        "A rejected numerical configuration is not absent transport physics",
        "Rejected candidate, failed evidence preserved",
    ),
    (
        "n01_numerical_convergence",
        "Are split steps accurate?",
        "Bounded timestep/solver audit",
        "Separated physical guards and temporal accuracy",
        "Accuracy does not determine physical parameters",
        "Numerical evidence",
    ),
    (
        "n02_higher_order_coupling",
        "Does CN/ABA improve accuracy?",
        "Manufactured/analytic higher-order tests",
        "Accepted optional CN and symmetric composition",
        "Default preservation; no observational validation",
        "Numerical infrastructure retained",
    ),
    (
        "n03_refined_baseline",
        "Can refined reference be recovered?",
        "Bounded refinements",
        "Saved reference and convergence evidence",
        "Problem-specific accuracy",
        "Numerical reference evidence",
    ),
    (
        "n04_extended_coupling",
        "Is extended coupling reliable?",
        "Stage and developed-state checks",
        "Preserved stage/quadrature/physical accounting",
        "Not a parameter-adequacy proof",
        "Numerical evidence",
    ),
    (
        "v01_transport_verification",
        "Is paired transport conservative?",
        "Uniform tracer/shared-face checks",
        "Mass/heat identities verified",
        "Zero incoming anomaly remains a closure",
        "Physical consistency retained",
    ),
    (
        "v01e_modern_circulation",
        "Does modern mean circulation cover the domain?",
        "CNES supplied-reference preparation",
        "Modern source and supported face geometry retained",
        "Surface rather than observed layer mean",
        "Candidate/source evidence",
    ),
    (
        "v01f_circulation_consistency",
        "Do coverage choices preserve closure?",
        "Boundary/face consistency alternatives",
        "Complete-known-face support distinguishes missing transport",
        "Coverage is not velocity accuracy",
        "E3 support retained",
    ),
    (
        "v01g_expanded_cnes_transport",
        "Can expanded CNES support run?",
        "E3 complete-known-face transport",
        "92.630156% transport coverage in accepted lineage",
        "Active fringe remains thermally forced without E3 transport",
        "Mean CNES/E3 retained",
    ),
    (
        "v01g2_targeted_convergence",
        "Are targeted intervals converged?",
        "Bounded temporal refinements",
        "Targeted convergence evidence retained",
        "Not all trajectories certified by one check",
        "Numerical diagnostic",
    ),
    (
        "v01g3_zero_initialized_policy",
        "Which zero-start numerical policy?",
        "One-day schemes at February gate",
        "One-day CN/ABA provisional only",
        "Developed-state V02 subsequently failed",
        "Superseded by V02-R half-day",
    ),
    (
        "v02_fixed_layer_baseline",
        "Does one-day baseline pass developed checks?",
        "Zero-start five-year intended trajectory",
        "Failed original developed-state numerical gate",
        "Do not splice failed states into recovered run",
        "Failed, preserved",
    ),
    (
        "v02r_fixed_layer_baseline",
        "Can baseline pass unchanged guards?",
        "Fresh zero-start reference/control with half-day CN/ABA",
        "60intervals/61states1979–84; bounded checks accepted",
        "Noncoeval with Argo; numerical acceptance not physical validation",
        "Accepted numerical/physical reference",
    ),
    (
        "o01_argo_fixed_layer_observations",
        "What is the observed target?",
        "Native-H physical-volume integration of mapped profiles",
        "Original overlap operator and support retained",
        "Mapped profiles/thermodynamic conventions require qualification",
        "Observation operator retained",
    ),
    (
        "o01t_argo_potential_temperature",
        "Are temperature conventions compatible?",
        "Mean-plus-anomaly T/SP conversion to potential temperature0dbar",
        "180months2004–2018;22,052 common footprints retained",
        "Historical conventions conditional; mapped subfreezing sample retained",
        "Qualified observational candidate",
    ),
    (
        "o02_statistical_evaluation",
        "Is V02-R statistically adequate?",
        "1979–84 model versus ArgoA/B and six windows",
        "Local variance0.031961 versus coeval-window ArgoA0.181189K²",
        "Noncoeval; overlapping windows not confidence intervals",
        "Method accepted, adequacy not established",
    ),
    (
        "v03a_atmospheric_forcing_characterization",
        "What variability is represented?",
        "Offline original forcing reconstruction audit",
        "Pressure reconstruction and cross-source covariance diagnosed",
        "Conditional reconstruction is not atmosphere-only identification",
        "Diagnostic",
    ),
    (
        "v03b_expanded_seasonal_forcing",
        "Do seasonal24 regressions improve forcing?",
        "Seasonal expanded predictor fits versus original",
        "Seasonal candidate rejected; no production promotion",
        "More modes/seasonality not automatically more skill",
        "Rejected candidate",
    ),
    (
        "v03b2_expanded_annual_forcing",
        "Does annual24 alter temperature?",
        "Annual24 versus annual12 with fresh controls",
        "Local temperature variance+39.67% in original1979–84 contrast",
        "Insufficient amplitude; persistence/coherence remain excessive",
        "Working atmospheric reference, not default validation",
    ),
    (
        "v03c_temperature_variability_budget",
        "Where is variability lost?",
        "Accepted full/control states and actual increments",
        "Controls already too persistent/coherent; transport further reduces variance",
        "Combined circulation/exchange/boundary contrast, not separate ablations",
        "Diagnostic",
    ),
    (
        "v03d_zero_diffusion",
        "Is diffusion the main deficit?",
        "Kappa0 full/control versus1000",
        "Variance rises modestly; deep deficit persists; boundary texture grows",
        "Operator-removal limiting case, not fitted kappa",
        "Not promoted;1000 retained",
    ),
    (
        "v03e_transport_boundary_diagnosis",
        "How much is boundary/support implicated?",
        "Original interior and interface classifications",
        "Boundary effects and unsupported fringe distinguished",
        "No independent external reservoir validation",
        "Diagnostic, original masks retained",
    ),
    (
        "v03f_radiative_forcing",
        "Does reconstructed radiation help?",
        "Radiative forcing sensitivity diagnostics",
        "Rejected radiative representation retained as negative evidence",
        "Rejection does not show real radiation is unimportant",
        "Rejected representation",
    ),
    (
        "v03g_surface_feedback",
        "Is SST feedback separable?",
        "Lag estimator audit and conditional forcing overlap",
        "Gamma16.072239642825945 reproduced; mean local SST/layer correlation0.5546",
        "SST feedback not fixed-layer feedback; spatial spread not mean uncertainty",
        "Closure unverified, no replacement",
    ),
    (
        "v03h_effective_surface_exchange",
        "Can exchange closure be inferred?",
        "Season/H-aware offline exchange comparisons",
        "Conditional closure evidence, not prognostic validation",
        "Observed SST conditioning and predictor mismatch",
        "Not promoted",
    ),
    (
        "v04a_subsurface_anomaly_diagnosis",
        "Are incoming anomalies negligible?",
        "Original base profiles and applied incoming transport",
        "Nonzero mapped base anomalies on qualified support",
        "Incomplete support and transport weighting",
        "Diagnostic",
    ),
    (
        "v04b_prescribed_subsurface",
        "Does prescribed base anomaly matter?",
        "B1 versus contemporary B0 and matched control",
        "Global variance+24.58%;deep+77.40%",
        "Argo-conditioned source/fallback, worse persistence; not independent hindcast",
        "Sensitivity retained, source not promoted",
    ),
    (
        "v04c_statistical_subsurface_memory",
        "Can history-only closure replace observations?",
        "Predefined held-out A/M/AM alternatives",
        "M improves tendency MSE13.78%, fails joint covariance/structure adequacy",
        "History mapping and coupled predictor mismatch",
        "No closure promoted",
    ),
    (
        "v04d_unreconstructed_atmospheric_forcing",
        "Is PC reconstruction limiting?",
        "D0/D1 raw atmosphere versus B0/B1",
        "D0 variance0.066085;D1 0.073237K²;deep D1−B1 only0.88%",
        "Changed matched reservoirs and surface feedback ambiguity",
        "Diagnostic, annual24 retained",
    ),
    (
        "v04e_atmospheric_representation",
        "Can joint representation retain relevant forcing?",
        "Offline F72 versus pressure reconstruction",
        "F72 candidate targets joint atmospheric tendency variability",
        "Forcing fit not temperature adequacy",
        "Bounded F experiment authorized historically",
    ),
    (
        "v04f_f72_historical_forcing",
        "Does F72 improve actual temperatures?",
        "F0 versus B0,D0 with fresh control",
        "Local variance about0.06072K²; deep/structural deficits remain",
        "Not independent atmosphere/temperature validation",
        "F72 not promoted",
    ),
    (
        "v04g_observed_heat_budget",
        "What observed budget is unexplained?",
        "Mapped state operators on179midpoint intervals",
        "Large intermediate/deep residual and mean-advection contribution",
        "Lifted gradients, temporal quadrature and shared observations",
        "Diagnostic, no residual forcing",
    ),
    (
        "v04g2_transport_representativeness",
        "How faithful is residual mapping?",
        "R+A algebra; perfect-model native/lifted snapshot/increment contrasts",
        "ResidualB RMS0.028933→0.015960K/day when evaluated A omitted",
        "Algebraic omission not physical ablation; smooth models not observed error bound",
        "Mapping limitations demonstrated",
    ),
    (
        "v04h_depth_dependent_circulation",
        "Does relative shear alter surface-through-H?",
        "Conditional Argo shear correction to CNES reference",
        "Layer−surface vector RMS5.165mm/s;speed ratio0.96751",
        "Absolute reference unverified; shallow support48.28%",
        "Mean retained, no production correction",
    ),
    (
        "v04h2_coeval_surface_reference",
        "Does coeval DUACS reference matter?",
        "Daily regional DUACS→180monthly means; same H/shear support",
        "5479unique dates; substantial monthly velocity anomalies",
        "Shared MDT, processing/epoch confounding; variance not heat transport",
        "Mean branch closed; source foundation retained",
    ),
    (
        "v04i_anomalous_geostrophic_transport",
        "Can observed geostrophic anomalies explain residual?",
        "Offline variable-H paired source/observed residual contrasts",
        "Large conditional sources worsen matched residual diagnosis",
        "Depth products and observation gradients not identified true heating",
        "No integration or additive source promotion",
    ),
    (
        "v04i2_anomalous_transport_representativeness",
        "Are large source scales numerical artifacts?",
        "Native/footprint paired benchmarks and direct-gradient examples",
        "Independent source reproduced1.35e−15K/day; direct gradients do not collapse scale",
        "No full observational error bound or absolute 3D transport closure",
        "Anomalous-geostrophic integration branch deferred/closed",
    ),
    (
        "v04j_complete_flux_replay",
        "Does complete realized flux repair adequacy?",
        "J1 links raw radiation addition and explicit gamma0, fresh control",
        "Variance0.258461 versusArgo0.181189;patternr0.03622;native−39/+35K",
        "Not factorial damping contrast; fixed historical realized flux lacks response to modelT",
        "Negative multi-metric result; branch closed",
    ),
    (
        "v04j2_damping_sensitivity",
        "Was uniform gamma sensitivity overlooked?",
        "Gamma8/B0gamma16.07224/gamma24; identical annual24 maps, each matched control",
        "Variance0.060058/0.042920/0.033841;deep low case only15.80%observed",
        "Low gamma worsens persistence/pattern; high gamma increases spatial distance coherence",
        "No coefficient/map promotion; J3 deferred",
    ),
]


def synthesize(root):
    out = root / OUT
    inputs = {}

    def opened(path):
        path = Path(path)
        inputs[str(path.relative_to(root))] = checksum(path)
        return read(path)

    old = root / "runs/scientific_analysis/v04j_complete_flux_replay/response"
    new = root / "runs/scientific_analysis/v04j2_damping_sensitivity/response"
    products = {}
    for key in [
        "statistics",
        "EOFs",
        "observed_basis_projections",
        "EOF_subspace_similarity",
        "sensitivities",
        "spatial_coherence",
        "variance_pattern_comparisons",
        "grid_diagnostics",
        "integrated_physical_ledgers",
        "quadratic_budgets",
        "finite_response_identities",
    ]:
        a, b = opened(old / f"{key}.json"), opened(new / f"{key}.json")
        if key == "statistics":
            for name in ["B0", "Argo_A", "B_control"]:
                np.testing.assert_allclose(
                    a[name]["Global"]["area_mean_local_variance_K2"],
                    b[name]["Global"]["area_mean_local_variance_K2"],
                    rtol=0,
                    atol=1e-12,
                )
        products[key] = {
            "records": a | b,
            "source_by_record": {
                n: str((new if n in b else old).relative_to(root) / f"{key}.json")
                for n in a | b
            },
            "qualification": "Retained values, no metric renormalization; absent records explicitly absent, not zero",
        }
    save(out / "comparison_products.json", products)
    lineage = []
    for stem, question, change, finding, caveat, status in LINEAGE:
        path = root / "docs" / (stem + ".md")
        text = path.read_text()
        inputs[str(path.relative_to(root))] = checksum(path)
        configs = sorted(set(re.findall(r"\.\./(configs/[^)\s`]+\.toml)", text)))
        for name in configs:
            if (root / name).exists():
                inputs[name] = checksum(root / name)
        evidence = sorted(set(re.findall(r"\.\./(runs/[^)\s`]+)", text)))
        lineage.append(
            dict(
                report=str(path.relative_to(root)),
                question=question,
                actual_change_and_control=change,
                quantitative_finding=finding,
                limitations=caveat,
                status=status,
                configurations=configs,
                retained_evidence_references=evidence,
                exact_report_sha256=checksum(path),
            )
        )
    save(out / "experiment_matrix.json", lineage)
    # Reuse exact original observed window/context and noncoeval baseline products.
    o02 = root / "runs/scientific_analysis/o02_statistical_evaluation"
    for name in [
        "sampling_windows",
        "regional_statistics",
        "sensitivities",
        "physical_context",
    ]:
        save(out / ("O02_" + name + ".json"), opened(o02 / (name + ".json")))
    memory = {}
    for h in ["north", "south"]:
        path = root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        inputs[str(path.relative_to(root))] = checksum(path)
        taupath = (
            root
            / f"runs/scientific_analysis/v04j2_damping_sensitivity/analytical_{h}.nc"
        )
        inputs[str(taupath.relative_to(root))] = checksum(taupath)
        with xr.open_dataset(path) as d, xr.open_dataset(taupath) as t:
            active = d.active.values.astype(bool)
            area = d.area.values[active]
            depth = d.H.values[active]
            for gamma in [8.0, 16.072239642825945, 24.0]:
                for label in ["surface", "surface_plus_obduction"]:
                    rate = 1 / (t[f"tau_{label}_{gamma}"].values * 86400)
                    for group, mask in {
                        "all": np.ones(len(area), bool),
                        "H_lt50": depth < 50,
                        "H_50_150": (depth >= 50) & (depth < 150),
                        "H_ge150": depth >= 150,
                    }.items():
                        for years in [1, 5]:
                            factors = local_window_factors(
                                rate[mask], years * 365.2425 * 86400
                            )
                            memory[f"{h}/{gamma}/{label}/{group}/{years}yr"] = {
                                k: float(np.average(v, weights=area[mask]))
                                for k, v in factors.items()
                            }
                            memory[f"{h}/{gamma}/{label}/{group}/{years}yr"][
                                "area_fraction_initial_amplitude_over_0.1"
                            ] = float(
                                np.average(
                                    factors["initial_amplitude_fraction"] > 0.1,
                                    weights=area[mask],
                                )
                            )
    save(
        out / "initial_memory.json",
        {
            "records": memory,
            "support": "Original solver-active E3 cell area and native computational H groups, NOT observation effective-H groups",
            "qualifications": "Unit initial error decay, unknown actual error amplitude; 0.1 is descriptive not acceptance. OU finite-window illustration assumes local white forcing, not actual annual24 or coupled equilibration; continuous-time demeaned window, not discrete60sample estimator.",
        },
    )
    save(out / "source_fingerprints.json", inputs)
    return {"complete": True, "lineage_rows": len(lineage), "new_ocean_integrations": 0}


# Meaning / category / justification and implementation / dynamic evidence /
# identifiability / consequences / further-investigation decision.
ASSUMPTIONS = [
    (
        "Single fixed-layer Theta",
        "Framework/user architecture",
        "Czaja fixed late-winter prism; one prognostic layer, not SST",
        "No controlled architecture alternative",
        "Seasonal SST/layer mismatch; not surface temperature validation",
        "Changes all variance/memory and physical target",
        "Retain; do not add layers before initialization audit",
    ),
    (
        "H(x)",
        "Framework fixedness; empirical prescribed depth",
        "Maximum climatological MLD; ERA5-target bilinear selected H; volume=A*H",
        "Legacy573-month diffusion-only containing-cell/bilinear comparison; NO fully coupled H/Argo-target sensitivity",
        "MLD definition/interpolation/coverage; not a free amplitude multiplier",
        "Heat capacity, gamma/H, heating/H, H*u_geo, Ekman/H, divergence/exchange, harmonic-H diffusion and observation volumes all change",
        "Not next; any future alternative requires coherent transport/exchange/target reconstruction",
    ),
    (
        "rho=1025,cp=3990",
        "Physical constant approximations",
        "Fixed seawater heat capacity scaling",
        "No targeted dynamic sensitivity",
        "Small constitutive approximation versus much larger closure/initialization ambiguity",
        "Together scale heat capacity/source/relaxation and budgets",
        "No present evidence prioritizes tuning constants",
    ),
    (
        "gamma=16.072239642825945",
        "Empirical closure",
        "Positive reliable primary SST-leading turbulent lag1, area-weighted extratropical estimate",
        "YES J2 gamma8/24 full/control; J1 is linked radiation/gamma change, NOT isolated",
        "SST feedback not fixed-layer feedback; spatial spread not mean confidence interval; source overlap",
        "Variance/persistence compete; distance coherence and pattern correlation respond differently",
        "Retain original; J3 deferred, no optimum or fit",
    ),
    (
        "Atmospheric turbulent forcing",
        "Empirical prescribed reconstruction",
        "Annual24 intercept-free pressure-PC maps and historical PCs; downward-positive W/m2",
        "YES annual12/24, rawD0/D1, F72F0 with matched controls",
        "Target contains feedback; fold reconstruction not independent future forcing",
        "Reconstruction suppresses amplitude/complexity; reservoir also changes",
        "Keep annual24 fixed in next initialization comparison",
    ),
    (
        "Radiative exchange",
        "Omitted forcing/closure choice",
        "No radiation in reference; J1 adds rawSW/LW and removes gamma",
        "Linked J1 only for complete realized replay; no isolated current positive-gamma radiation trajectory",
        "Realized flux has historical SST feedback and does not respond to modelT",
        "Can raise variance but cause drift/extremes; not a missing-source correction by fiat",
        "Closed replay branch; no new radiation implementation",
    ),
    (
        "Anomalous Ekman heating",
        "Framework term with empirical forcing/background",
        "-rho*cp*M_Ek_prime dot grad(background); separate from mean-flow anomaly advection",
        "Retained in controlled trajectories; no isolated accepted current full-model on/off attribution",
        "Stress reconstruction, background gradient, missing covariance; not an air-sea flux",
        "H-scaled heating, patterns and signed source covariance",
        "Retain; no duplicate Ekman transport source",
    ),
    (
        "Background temperature gradient",
        "Prescribed empirical proxy",
        "Original annual ERA5 surface climatological gradient for Ekman; not measured layer mean",
        "No isolated current dynamical background-gradient sensitivity; I2 offline examples",
        "Epoch/surface-depth mismatch; variable-H averaging and differentiation do not commute",
        "Heating amplitude/direction and low-frequency covariance",
        "Unresolved; keep fixed for fundamental initialization test",
    ),
    (
        "Mean geostrophic velocity",
        "Prescribed empirical field",
        "CNES surface reference extended through fixedH; E3 supported faces",
        "No physically isolated accepted current mean-replacement trajectory; H/H2 offline shear/anchor audits",
        "No independent absolute layer current; MDT/epoch/vertical covariance",
        "Advection, divergence, exchange, boundaries and spatial redistribution",
        "Retain CNES/E3; mean-replacement branch closed for now",
    ),
    (
        "Mean Ekman transport",
        "Theoretical closure with prescribed stress",
        "Coriolis-based depth-integrated transport; mean velocity M/H",
        "No isolated current dynamical sensitivity",
        "Stress mean/Coriolis/support and vertical distribution",
        "H-dependent horizontal transport, pumping and paired divergence",
        "Retain; no tropical extension or arbitrary multiplier",
    ),
    (
        "Horizontal anomaly advection",
        "Governing process plus numerical representation",
        "Shared outward volume faces, conservative MUSCL-MC/RK2",
        "Combined full/control comparisons; legacy blends are NOT clean physical ablations",
        "Mean through-H proxy, solver-native0.5deg support and boundaries",
        "Redistribution and variance/pattern/persistence through correlations",
        "Do not infer independent causal variance from quadratic allocation",
    ),
    (
        "Paired vertical exchange",
        "Mass consistency plus empirical coarse closure",
        "D=sumF;Bup=maxD,0;Bdown=max(-D,0);lambda=Bup/(AH)",
        "Full/control changes it with advection; no isolated consistent rate change",
        "Net coarse exchange loses unresolved gross exchange; diagnosticSu is not same quantity",
        "Relaxation, source covariance, low-frequency memory",
        "Retain mass pairing and positive upward sign, no free exchange tuning",
    ),
    (
        "Subduction tracer export",
        "Governing mass/tracer identity",
        "Downward exported anomaly equals cell anomaly, -Bdown*Tcell",
        "Analytical uniform-tracer/face tests; not an independent fitted parameter",
        "Unknown unresolved pathways are outside this closure",
        "Conservation and transport covariance",
        "No independent sign/scale sensitivity justified",
    ),
    (
        "Incoming base anomaly",
        "Boundary/interior empirical closure",
        "Reference zero anomaly; B1 prescribed Argo at originalH with original fallback",
        "YES B1 versusB0 (conditional observed source)",
        "Incomplete incoming support and shared observational target; no self-contained prognostic interior",
        "Deep variance gain but persistence/covariance limitations",
        "Zero retained as limitation; rejected statistical closure not reopened",
    ),
    (
        "Horizontal kappa=1000",
        "Empirical subgrid closure",
        "Conservative div(kappa*H*gradT)/H with harmonic faceH",
        "YES V03D kappa0 limiting full/control",
        "Zero case not calibrated physical diffusivity; resolution/closure dependence",
        "Smooths spatial structure and damps quadratic measure; deep deficit persists",
        "Retain1000; no further tuning before initialization assessment",
    ),
    (
        "Artificial inflow reservoir",
        "Discretionary boundary methodology",
        "Fresh parameter/forcing-matched no-advection/no-obduction control; physical-time endpoint interpolation",
        "Reservoir changes with forcing/gamma; not independently isolated history choice",
        "No independent open-ocean boundary truth; conditional external heat supply",
        "Signed imports, coherence and long-history response",
        "Next reference must have equally long matched reservoir; do not hold incompatible boundary histories",
    ),
    (
        "Coasts, periodic seam and pole",
        "Geometry plus numerical boundary choices",
        "Impermeable represented coasts, periodic longitude, volume-reduced shared polar thermal DOF",
        "Analytical/numerical checks, no isolated physical boundary-geometry sensitivity",
        "Source resolution/coastal gaps and shared-cap representativeness",
        "Local extremes/gradients and spatial support",
        "Retain and audit; no domain changes",
    ),
    (
        "Active mask/E3 fringe",
        "Prescribed coverage and computational policy",
        "Original thermally active domain larger than known-face E3 transport support",
        "Offline original interior/fringe sensitivities; no clean new dynamical mask ablation",
        "Primary observations include partial support; restricted samples not representative of all domain",
        "Fringe drift/extremes (especiallyJ1), altered mixing and coherence",
        "Keep original primary support and explicit interior checks",
    ),
    (
        "Initial Theta=0",
        "Discretionary experimental initial condition",
        "Exactly zero1Feb2008 in contemporary60-interval experiments",
        "No controlled current warm/long-history versus zero pair; old observed initialization used different model",
        "Unknown true initial layer and reservoir state; short windows confound memory",
        "Transient variance suppression or drift; long modes may survive first-year deletion",
        "YES highest-priority longer controlled history/initialization comparison",
    ),
    (
        "Five-year evaluation window",
        "Discretionary sampling choice",
        "60equal-weight completed endpoints; no monthly-mean invention",
        "First-year/calendar/interior offline sensitivities; no longer accepted current reference trajectory",
        "Stationarity, low-frequency realization and spin-up not separately identified",
        "Sample variance, EOFs and long lags depend strongly on finite record",
        "YES same next initialization/history comparison; no interdecadal skill claim now",
    ),
    (
        "Anomaly-reference conventions",
        "Empirical statistical definition",
        "Forcing full1979–2026calendar climates; Argo2004–2018; local window centring for variances",
        "Existing climate-offset diagnostics, no retuned trajectory reference",
        "Zero in different climatologies is not same historical state; forcing five-year mean may be nonzero",
        "Signed drift/heat and low-frequency power; recentering removes real anomalies",
        "Retain references unchanged; distinguish from equilibration in next history assessment",
    ),
    (
        "O01 physical-volume operator",
        "Observation definition plus mapping approximation",
        "Sum native overlap A*H for profile-layer target; statistical weights then overlap AREA",
        "Offline constant/integral and G2 perfect-model roundtrip/native/lifted tests, no target alteration",
        "Mapped1deg profiles, subgridH, incomplete vertical support; gradients not recoverable at native resolution",
        "Variance smoothing, gradient/covariance errors and depth attribution",
        "Keep fixed; no new observed target or interpolation",
    ),
    (
        "Argo thermodynamic/profile assumptions",
        "Empirical observation conventions",
        "Qualified mean+anomaly T/SP, potentialT referenced0dbar, original no-gap/extrapolation rules",
        "O01-T controlled conversion; no new observational product",
        "Mapped cold outlier, sparse coverage and unquantified errors; salinity not an added prognostic state",
        "Observed target variance/structure, shared source-validation dependence",
        "Record unresolved; do not invent error bounds",
    ),
    (
        "Monthly endpoints versus observations",
        "Sampling/operator approximation",
        "Actual model month ends versus mapped monthly Argo estimates",
        "G2 snapshot versus finite-interval operator/quadrature benchmarks",
        "Monthly average products omit within-month covariance and intermediate states",
        "Gradient, tendency, high-frequency variance and apparent residual",
        "Keep meanings explicit; no relabelling or interpolation",
    ),
    (
        "CN/ABA,dt0.5d,CFL0.25,CG1e-14",
        "Discretionary verified numerical choices",
        "Accepted half-day split diffusion/damping and explicit transport with original guards",
        "YES N01–N04,V02 failure/recovery and bounded checks for later cases",
        "Numerical convergence does not establish physical parameters or equilibrium",
        "Controls truncation/solver error, not observational adequacy",
        "Retain; focused gates for any later authorized integration",
    ),
    (
        "Unresolved anomalous ocean transport",
        "Missing physical-process hypothesis",
        "Not implemented in reference; I/I2 offline paired/gradient benchmarks",
        "No authorized dynamical anomalous-geostrophic integration",
        "Observed source scale/covariance and vertical/reference dependence unresolved",
        "Could alter structure/memory, but no demonstrated model variance gain",
        "Integration deferred/branch closed; not evidence mechanism unimportant",
    ),
]

UNCERTAINTIES = [
    (
        "Observational representativeness",
        "Conditional",
        "O01/O02 physical-volume support known; mapping smoothing/frontal/coastal errors not bounded",
        "Existing retained support/window comparisons reduce some sampling ambiguity; independent profile/error data needed for complete bound",
    ),
    (
        "Temperature/salinity conventions",
        "Conditional",
        "O01-T qualified potentialT preserves original source and cold mapped outlier",
        "Existing source audit only; improved conventions/validation require independent metadata/observations",
    ),
    (
        "Fixed-layer versus SST",
        "Strongly supported distinction; unresolved closure",
        "V03G winter/summer discrepancies; layer is not surface",
        "Existing paired diagnostics; a different physical target requires user architecture decision, not relabelling",
    ),
    (
        "Observation lift and horizontal gradients",
        "Strongly supported diagnostic error; true error unresolved",
        "G/G2 mapping and I2 variable-H derivative noncommutation",
        "Retained perfect-model evidence cannot bound sharper observed gradients; depth-resolved constraints needed",
    ),
    (
        "Monthly temporal meaning",
        "Strongly supported mismatch",
        "Model endpoints and observation monthly estimates differ",
        "Existing interval/snapshot benchmarks help; unknown submonthly covariance not reconstructed",
    ),
    (
        "Anomaly references and drift",
        "Conditional",
        "Forcing, Argo and local-window climates differ; no finite-window source recentering",
        "Existing raw means/references can be audited without integrating; effects on long-history model remain untested",
    ),
    (
        "Atmosphere/feedback separation",
        "Unresolved",
        "SST-linked turbulent target and predictor overlap; realized flux not responding to modelT",
        "No independent atmosphere-only identification or fitted fixed-layer gamma from current evidence",
    ),
    (
        "Uniform-gamma adequacy",
        "Strongly supported negative result within bracket",
        "J2 demonstrates sensitivity, no tested uniform coefficient resolves deficiencies",
        "Not uncertainty of a globally optimal gamma; no further fit or J3 implementation",
    ),
    (
        "Subsurface source support",
        "Conditional",
        "Original coverage/fallback and Argo conditioning; B1 not independent predictive validation",
        "Existing masks/covariance help; self-contained interior closure would need new constraints/architecture authorization",
    ),
    (
        "Mean circulation reference/vertical structure",
        "Conditional",
        "H/H2 modest relative shear does not independently validate absolute layer transport",
        "Shared MDT/reference epoch and missing depth products require independent constraints for absolute validation",
    ),
    (
        "Artificial boundaries",
        "Unresolved physical validity, verified accounting",
        "Matched reservoirs/imports exact numerically but external history is model-conditioned",
        "Long matched history can test initialization dependence; independent boundary truth not currently available",
    ),
    (
        "Unsupported active fringe",
        "Strongly supported local issue",
        "Original interior checks and J1 extreme anomalies",
        "Existing products separate influence; no primary mask replacement or general representativeness guarantee",
    ),
    (
        "Unresolved ocean processes",
        "Unresolved",
        "Residual and source benchmarks do not uniquely identify missing physics",
        "Requires physically identified products/closure, not residual fitting or new complexity by default",
    ),
    (
        "Finite historical sample",
        "Strongly supported limitation",
        "Five model years,15Argo years,47.8forcing years have different spectral resolution",
        "Existing O02 windows are descriptive dependent ranges, not confidence intervals; longer current reference needed",
    ),
    (
        "Initial-condition memory",
        "Unresolved actual coupled effect; local sensitivity demonstrated",
        "Known H/gamma/lambda permit slow local modes; first-year exclusion does not prove equilibrium",
        "New authorized controlled history comparison necessary to separate from stationary deep deficiency",
    ),
    (
        "Low-frequency adequacy",
        "Unsupported as validation",
        "Neither monthly deficit nor high persistence identifies realistic decadal spectrum",
        "Need equilibrated length-converged model spectra, independent holdout and uncertainty before decadal claims",
    ),
    (
        "Predictive independence",
        "Unsupported for conditioned experiments",
        "Argo-derived prescribed base source and target share data; historical forcing prescribed",
        "Need independent temporal/observational holdout and coupled closure validation; none invented here",
    ),
    (
        "H structural uncertainty",
        "Unresolved for current coupled target",
        "Legacy interpolation sensitivity exists, not physically consistent H/transport/Argo-target experiment",
        "Any future alternative requires coherent all-term and target rebuild; no H amplitude tuning",
    ),
    (
        "Numerical versus physical acceptance",
        "Strongly supported distinction",
        "Strict guards and convergence pass while statistics fail",
        "Existing tests bound numerical errors only; no physical adequacy inferred",
    ),
]


def verify(root):
    """Preserve the accepted parent chain and exact authorized document successors."""
    import hashlib
    import subprocess

    from ssta_model.historical_transport import verify_records

    out = root / OUT
    versions = read(out / "authorized_document_versions_final.json")
    for name, expected in read(out / "preservation_before.json").items():
        actual = checksum(root / name)
        if actual == expected:
            continue
        if name not in versions or actual != versions[name]["current_sha256"]:
            raise ValueError("Preserved evidence changed: " + name)
        matches = [
            p for p in versions[name]["exact_predecessors"] if p["sha256"] == expected
        ]
        if not matches:
            raise ValueError("Unknown historical document version: " + name)
        p = matches[0]
        raw = (
            (root / p["archive"]).read_bytes()
            if "archive" in p
            else subprocess.check_output(
                ["git", "show", p["revision"] + ":" + name], cwd=root
            )
        )
        assert hashlib.sha256(raw).hexdigest() == expected
    parent = root / "runs/scientific_analysis/v04j2_damping_sensitivity"
    receipt = read(parent / "completion_receipt.json")
    assert receipt["complete"]
    for name, digest in receipt["proof_sha256"].items():
        assert checksum(parent / name) == digest
    verify_records(root, read(out / "source_fingerprints.json"))
    verify_records(root, read(out / "integrity.json"))
    for m in out.glob("**/manifest.json"):
        verify_records(m.parent, read(m))
    old = read(
        root / "runs/scientific_analysis/v04f_f72_historical_forcing/preflight.json"
    )
    other = root.parent / "globetest"
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == old["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == old["sibling_status"]
    )
    assert checksum(other / ".gitignore") == old["sibling_ignore_sha256"]
    assert read(out / "software_verification.json")["passed"]
    assert read(out / "decision.json")["recommended_action_executed"] is False
    subprocess.check_call(
        [
            "git",
            "merge-base",
            "--is-ancestor",
            "5fccd41ef4fe818d3d5474c56682f2ad428cd145",
            "HEAD",
        ],
        cwd=root,
    )
    return {
        "verified": True,
        "sealed_records": len(read(out / "integrity.json")),
        "accepted_parent_chain_reused_with_unchanged_proofs": True,
        "J2_products_and_exact_document_versions_preserved": True,
        "globetest_unchanged": True,
        "ocean_integrations": 0,
        "new_acquisitions": 0,
        "new_physical_implementation": False,
        "recommended_next_action_executed": False,
    }
