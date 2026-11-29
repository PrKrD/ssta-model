import { test } from "node:test";
import assert from "node:assert/strict";
import { loadModule } from "./load-module.mjs";
const { sstInformation } = await loadModule("../src/ui/ExperimentInfo.ts");
const manifest = {
  grid: { cells: [{ west: 10, east: 10.5 }] },
  timestamps: ["1979-02-01T00:00:00Z", "1984-02-01T00:00:00Z"],
  description: "Scientific caveats, closure formula and provenance retained",
  parameters: { gamma_w_m2_k: 16.072239642825945, kappa_m2_s: 1000,
    atmospheric_forcing: true, ekman_mean_gradient: true, advection: true,
    ekman_forcing: "mean", obduction: true, obduction_scheme: "paired" },
};
test("baseline summary shows actual period, sensible units and five independent statuses", () => {
  const original = structuredClone(manifest);
  const info = sstInformation("📌 Baseline SST", manifest);
  assert.equal(info.title, "📌 Baseline SST");
  assert.equal(info.metadata, [
    "1 Feb 1979 – 1 Feb 1984 · 0.5°",
    "γ = 16.07 W m⁻² K⁻¹ · κ = 1,000 m²/s",
    "Atmospheric heat forcing: ON", "Ekman heating: ON", "Horizontal advection: ON",
    "Variable Ekman circulation: OFF", "Obduction: ON",
  ].join("\n"));
  assert.deepEqual(manifest, original, "stored scientific metadata stays intact");
  assert.doesNotMatch(info.metadata, /closure|caveats|colour|paired|Baseline/);
});
test("ordinary previews use their own period and process choices, retaining zero parameters", () => {
  const info = sstInformation("3", { ...manifest,
    timestamps: [manifest.timestamps[0], "1981-01-01T00:00:00Z"],
    parameters: { gamma_w_m2_k: 0, kappa_m2_s: 0, atmospheric_forcing: false,
      ekman_mean_gradient: false, advection: false, ekman_forcing: "pc", obduction: false },
  });
  assert.equal(info.title, "Experiment 3");
  assert.match(info.metadata, /1 Feb 1979 – 1 Jan 1981/);
  assert.match(info.metadata, /γ = 0 W m⁻² K⁻¹ · κ = 0 m²\/s/);
  for (const label of ["Atmospheric heat forcing", "Ekman heating", "Horizontal advection", "Obduction"])
    assert.match(info.metadata, new RegExp(`${label}: OFF`));
  assert.match(info.metadata, /Variable Ekman circulation: ON/);
});
test("legacy missing metadata uses existing process defaults and explicit unknown parameters", () => {
  const info = sstInformation("Legacy SST", { ...manifest, parameters: undefined });
  assert.equal(info.title, "Legacy SST");
  assert.match(info.metadata, /γ = — .*κ = —/);
  assert.match(info.metadata, /Atmospheric heat forcing: ON/);
  assert.equal((info.metadata.match(/: OFF/g) ?? []).length, 4);
  assert.doesNotMatch(info.metadata, /undefined|NaN/);
});
