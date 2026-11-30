# Scientific notation: Czaja (25 November 2026)

Checked directly against A. Czaja, *Notes on slab mixed layer heat and salt
budgets: long timescales*, dated **25 November 2026**, Equations (1)–(8) and
(12)–(17). The inspected local PDF is `MLheat-subduction-updated.pdf`, SHA-256
`b1d884e5b28f7f457e1a3271dde89dc57e3f7b3b5a05c1aa5f263300880b6255`.
Text and rendered pages were checked; diagnostic copies remain ignored under
`runs/notation_standardisation/`. The source PDF was neither modified nor committed.

| Canonical symbol | Meaning, units and sign | Existing code/data spelling (unchanged) |
|---|---|---|
| \(H\) | Fixed geographically varying late-winter layer depth, m | `H`, selected `*_surface_h_era5_bilinear.nc` |
| \(h\) | Seasonal mixed-layer depth, m; notes only | No evolving seasonal-depth state; local loop variable `h` is not this quantity |
| \(\Theta\) | Temperature averaged vertically over fixed H, K, Eq. (1) | Physical interpretation; not an additional model state |
| \(\Theta'\) | Fixed-layer temperature anomaly, K; positive warm | `sst_anomaly`, `initial`, `state`, `temperature_anomaly_k` in relevant interfaces |
| \(\Theta'_b\) | Subsurface/base anomaly, K; equals local anomaly for subduction in Eqs. (5)–(6) | Current upward inflow assumes zero anomaly; not water at 0°C |
| \(\overline\Theta\) | Fixed background temperature, K | `sst_climatology` equal-twelve-month annual mean; provisional ERA5 surface proxy, not measured depth-average |
| \(\mathbf V_{\mathrm{Ek}}\) | **Mean depth-integrated Ekman transport**, m²/s | Mean `M_x`, `M_y`, `Mx`, `My`; legacy equation metadata `M_Ek`; schemas unchanged |
| \(\mathbf V'_{\mathrm{Ek}}\) | Anomalous depth-integrated Ekman transport, m²/s | Slope-only original-PC stress contraction; `mx`, `my` in `transport_heating` |
| \(\mathbf v_{\mathrm{geo}}\) | Mean geostrophic horizontal velocity, m/s; east/north components | `u_geo`, `v_geo`, supplied `u`, `v` |
| \(\mathbf v\) | Notes' mean horizontal velocity: \(\mathbf v_{\mathrm{geo}}+\mathbf V_{\mathrm{Ek}}/H\), m/s | Mean `east`, `south` face transports derived from this circulation |
| \(w_{\mathrm{Ek}}\) | Ekman pumping, m/s; **positive upward** | `w_Ek`; spherical divergence of depth-integrated transport |
| \(S_u\) | Subduction, m/s; **positive downward**, negative obduction, Eqs. (2), (7), (12) | `S_u`, `Su`; coarse `paired_S_u` is a distinct discrete estimate |
| \(Q'_s\) | Notes' effective surface forcing, W/m²; positive warms; includes turbulent, radiative and Ekman effects | No single observational model input; enabled sources/damping are recorded separately |
| \(Q'_{\mathrm{Ek}}\) | Effective Ekman mean-gradient heating, W/m²; positive warms, not an air–sea flux | `ekman_mean_gradient_forcing`, `ekman_mean_gradient_J`, heating `coefficient` maps |
| \(F'\) | Notes' broad atmospheric stochastic forcing in Eq. (4), W/m²; includes radiative and Ekman effects | **Not** identical to the model's turbulent regression |
| \(F'_{\mathrm{turb}}\) | Project's prescribed latent-plus-sensible turbulent forcing, W/m²; downward positive | `forcing`, `beta`, `coefficient`, `atmospheric_forcing_J`; excludes separately applied Ekman heating and radiative forcing |
| \(\gamma\) | Surface damping, W/(m² K); nonnegative damps either anomaly sign | `gamma_w_m2_k` |
| \(\kappa\) | Horizontal diffusivity, m²/s; nonnegative | `kappa_m2_s` |
| \(\rho_o\) | Reference seawater density, kg/m³ | `rho`, `rho0`, `rho_kg_m3`; 1025 unchanged |
| \(c_o\) | Seawater specific heat, J/(kg K) | `cp`, `cp_j_kg_k`; 3990 unchanged |
| \(\nabla_h\) | Spherical horizontal gradient/divergence, inverse m spatial metric | Native spherical derivatives and conservative face geometry |
| \(\mathcal V_i=A_iH_i\) | **Scalar cell volume**, m³; distinct from vector Ekman transport | `volume`, `geometry.mass`, `diffusion_mass`, legacy mass-matrix `M` and equation metadata `V_i` |
| \(F_{if}\) | Project finite-volume face volume flux, m³/s; outward positive | `east`, `south`, `outward`; distinct from heating \(F'\) |

## Notes and project extensions

The notes advect anomalies with **mean circulation**. The optional project
PC-variable extension instead uses
\(\mathbf v(t)=\mathbf v_{\mathrm{geo}}+[\mathbf V_{\mathrm{Ek}}+\mathbf V'_{\mathrm{Ek}}(t)]/H\).
The pinned baseline uses mean circulation, but original historical PCs still drive
both \(F'_{\mathrm{turb}}\) and
\(Q'_{\mathrm{Ek}}=-\rho_oc_o\mathbf V'_{\mathrm{Ek}}\cdot\nabla_h\overline\Theta\).
Those PCs are prescribed observations-derived sequences, not newly generated
stochastic processes. No radiative regression or covariance correction is implied.
The unprimed Ekman heating in notes Eq. (16) absorbs Ekman advection into a
heat-flux term; it must not be added wholesale on top of the model’s explicit
Ekman advection of anomalies. The separately implemented primed term here is
only anomalous transport across the fixed background gradient.

Czaja's broad \(F'\) must not replace the narrower \(F'_{\mathrm{turb}}\) in our
equations. Our effective source numerator is
\(F'_{\mathrm{turb}}+Q'_{\mathrm{Ek}}-\gamma\Theta'\), with independent switches
and separate heat ledgers. Existing labels/identifiers `F`, `Q`, `M_x`, `M_y`,
`rho`, `cp`, `T` and ASCII `Theta` in code, serialized metadata and historical
records retain their original schemas; this table provides their interpretation.

The paired coarse closure uses the **actual horizontal face divergence**:
\(D_i=\sum_f F_{if}\), \(B_{\mathrm{up},i}=\max(D_i,0)\),
\(B_{\mathrm{down},i}=\max(-D_i,0)\),
\(S^{\mathrm{paired}}_{u,i}=-D_i/A_i\),
\(\lambda_i=B_{\mathrm{up},i}/\mathcal V_i\).
It is a numerical mass-budget approximation, not identical to the native
diagnostic \(S_u=-w_{\mathrm{Ek}}-\nabla_h\cdot(H\mathbf v_{\mathrm{geo}})\).
Taking positive parts after coarse aggregation loses unresolved gross exchange.
The baseline is notes-aligned, not an exact implementation of that native field.

## Dimensional corrections and retained diffusion

**Equation (8), page 3:** the PDF prints \(Q'_s\) directly in a K/s tendency,
although Eq. (4) defines it as a heat flux. The dimensionally consistent term is
\(Q'_s/(\rho_oc_oH)\), as in Eq. (3). The project's equations retain that scaling;
\(Q'_{\mathrm{Ek}}\) is W/m², while \(Q'_{\mathrm{Ek}}/(\rho_oc_oH)\) is K/s.

**Equation (17), page 5:** the preceding effective-velocity definition omits
\(1/H\). The dimensionally consistent algebraic expansion of Eq. (16) is

\[
\frac1H\nabla_h\cdot(\kappa H\nabla_h\Theta')
=\kappa\nabla_h^2\Theta'
+\frac{\nabla_h(\kappa H)}H\cdot\nabla_h\Theta',\qquad
\mathbf v^\star_{\mathrm{geo}}=-\frac{\nabla_h(\kappa H)}H.
\]

The velocity has units m/s; omitting H gives m²/s. The implemented operator stays
in its **conservative fixed-depth divergence form**, with unchanged harmonic face
H and finite-volume solver. No new advecting current or numerical splitting is
introduced by this notation. The notes' simplified \(\kappa\nabla_h^2\Theta'\)
form is not substituted for the geographically varying-H operator.
