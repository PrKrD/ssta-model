import { validateGrid, validateField, type GridGeometry, type NumericalField, type ColorScaleType } from "./field";
export interface StaticDefinition {
    id: string;
    name: string;
    units: string;
    colorScale: ColorScaleType;
    description: string;
    file: string;
    sha256?: string;
    population: number[];
}
export interface StaticManifest {
    timeLabel?: string;
    format: "sst-static-f32-v1";
    grid: GridGeometry;
    fields: StaticDefinition[];
    description: string;
}
export function validateStatic(input: unknown): StaticManifest {
    const m = input as StaticManifest;
    if (m?.format !== "sst-static-f32-v1" || !Array.isArray(m.fields) || !m.fields.length || typeof m.description !== "string")
        throw new Error("Invalid static manifest");
    const grid = validateGrid(m.grid), ids = new Set<string>();
    for (const f of m.fields) {
        if (!/^[a-z_]+$/.test(f.id) || ids.has(f.id) || f.file !== `${f.id}.bin` || !f.name?.trim() || !f.units?.trim() || !f.description?.trim() || !["sequential", "diverging"].includes(f.colorScale) || !Array.isArray(f.population) || !f.population.length || f.population.some((v, i) => !Number.isFinite(v) || (i > 0 && v < f.population[i - 1])))
            throw new Error("Invalid static field definition");
        ids.add(f.id);
    }
    return { ...m, grid };
}
// Presentation only: retain the source manifest and all numerical assets unchanged.
export function staticPresentation(field: StaticDefinition): StaticDefinition {
    return {...field,
        name: field.name.replace(" · native 0.25°", " · source-derived"),
        description: field.description.replace("Gamma=rho cp H lambda", "Γ_obd = ρₒcₒ H λ_obd").replace(/Native 0\.25°/g, "Source-grid").replace(/Native /g, "Source-grid ")
            + (["depth", "active", "ocean", "velocity_support", "speed", "subduction"].includes(field.id)
                ? " Source-derived diagnostic displayed on the 0.5° viewer grid." : ""),
    };
}
export class StaticData {
    private cache = new Map<string, Promise<NumericalField>>();
    constructor(readonly manifest: StaticManifest, private fetcher: typeof fetch = fetch, private base = "/data/static") { }
    visibleFields(): StaticDefinition[] { return this.manifest.fields.filter(f => f.id !== "native_core").map(staticPresentation); }
    population(id: string): readonly number[] { const f = this.manifest.fields.find(f => f.id === id); if (!f)
        throw new Error("Unknown static field"); return f.population; }
    async frame(id: string): Promise<NumericalField> {
        const f = this.manifest.fields.find(f => f.id === id);
        if (!f)
            throw new Error("Unknown static field");
        if (!this.cache.has(id))
            this.cache.set(id, (async () => {
                const response = await this.fetcher(`${this.base}/${f.file}`);
                if (!response.ok)
                    throw new Error("Static field unavailable; run python experiments/export_static_viewer.py");
                const buffer = await response.arrayBuffer();
                if (buffer.byteLength !== this.manifest.grid.cells.length * 4)
                    throw new Error("Static field size mismatch");
                const view = new DataView(buffer), values = Array.from({ length: this.manifest.grid.cells.length }, (_, i) => { const v = view.getFloat32(i * 4, true); if (!Number.isFinite(v))
                    return null; if (f.units === "fraction" && (v < 0 || v > 1))
                    throw new Error("Invalid support fraction"); if (f.colorScale === "sequential" && v < 0)
                    throw new Error("Negative nonnegative static quantity"); return v; });
                return validateField({ gridId: this.manifest.grid.id, ...staticPresentation(f), values, timeLabel: this.manifest.timeLabel ?? "Static scientific input · no simulation date" }, this.manifest.grid);
            })().catch(error => { this.cache.delete(id); throw error; }));
        return this.cache.get(id)!;
    }
}
export async function loadStatic(fetcher: typeof fetch = fetch, manifestUrl = "/data/static/manifest.json"): Promise<StaticData> {
    const response = await fetcher(manifestUrl, { cache: "no-cache" });
    if (!response.ok)
        throw new Error("Static assets missing: run python experiments/export_static_viewer.py");
    return new StaticData(validateStatic(await response.json()), (input, init) => fetcher(input, init),manifestUrl.slice(0,manifestUrl.lastIndexOf("/")));
}
