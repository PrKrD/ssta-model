import type { ComparisonData } from "../data/comparison";

/** Display-only summary; scientific descriptions and parameters remain in the manifest. */
export function sstInformation(name: string, manifest: ComparisonData["manifest"]) {
  const p = manifest.parameters;
  const number = (value?: number) => value !== undefined && Number.isFinite(value)
    ? new Intl.NumberFormat("en-GB", { maximumFractionDigits: 2 }).format(value) : "—";
  const date = (value: string) => new Intl.DateTimeFormat("en-GB", {
    day: "numeric", month: "short", year: "numeric", timeZone: "UTC",
  }).format(new Date(value));
  const resolution = manifest.grid.cells[0].east - manifest.grid.cells[0].west;
  const processes: [string, boolean][] = [
    ["Atmospheric heat forcing", p?.atmospheric_forcing !== false],
    ["Ekman heating", p?.ekman_mean_gradient === true],
    ["Horizontal advection", p?.advection === true],
    ["Variable Ekman circulation", p?.ekman_forcing === "pc"],
    ["Obduction", p?.obduction === true],
  ];
  return {
    title: /^\d+$/.test(name) ? `Experiment ${name}` : name,
    metadata: [
      `${date(manifest.timestamps[0])} – ${date(manifest.timestamps[manifest.timestamps.length - 1])} · ${number(resolution)}°`,
      `γ = ${number(p?.gamma_w_m2_k)} W m⁻² K⁻¹ · κ = ${number(p?.kappa_m2_s)} m²/s`,
      ...(manifest.fixedLayer ? [`V02-R · fixed-layer temperature anomaly Θ′, not strictly SST`,`CNES supplied / E3 · CN/ABA maximum ${manifest.fixedLayer.couplingDays} days · zero initialization`,`Tendencies are actual means over the preceding interval; no observational validation`] : []),
      ...processes.map(([label, enabled]) => `${label}: ${enabled ? "ON" : "OFF"}`),
      ...(manifest.historicalTransport ? [`Advection source: ${p?.advection_source === "blended" ? `${100*(p.prognostic_advection_weight??0)}% prognostic + ${100*(p.historical_advection_weight??0)}% historical (empirical)` : p?.advection_source === "historical" ? "ERA5 prescribed monthly tendency" : "prognostic model"}`,`Obduction source: ${p?.obduction_source === "historical" ? "ERA5 prescribed monthly tendency" : "prognostic model"}`,"Retrospective surface proxy · no independent forecast skill"] : []),
    ].join("\n"),
  };
}
