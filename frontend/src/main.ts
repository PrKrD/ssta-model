import "cesium/Build/Cesium/Widgets/widgets.css";
import "./style.css";
import { loadStatic } from "./data/static";
import { ExperimentData, loadCatalogue, type Catalogue, type ExperimentLayer } from "./data/experiments";
import type { InteractiveData } from "./data/interactive";
import type { GridCell } from "./data/field";
import { GridLayer } from "./globe/GridLayer";
import { GridPicking } from "./globe/GridPicking";
import { createViewer } from "./globe/Viewer";
import { LayerControls } from "./ui/LayerControls";
import { LayerLegend } from "./ui/LayerLegend";
import { Tooltip } from "./ui/Tooltip";
import { DampingControls } from "./ui/DampingControls";
import { PlaybackController } from "./PlaybackController";
import { PlaybackControls } from "./ui/PlaybackControls";
function element(id: string): HTMLElement { const e = document.getElementById(id); if (!e)
    throw new Error(`Missing element: ${id}`); return e; }
async function bootstrap(): Promise<() => void> {
    const fixed = await loadStatic(), grid = fixed.manifest.grid;
    let experiment: ExperimentData | null = null, interactive: InteractiveData | null = null, nativeData: InteractiveData | null = null;
    let experimentId = "static", selected = "depth", index = 0, generation = 0, disposed = false;
    let catalogue: Catalogue = { experiments: [], responsePopulation: null };
    const isStatic = () => experimentId === "static";
    const isFixedLayer = () => isStatic() || ["depth", "coverage", "obduction_gamma"].includes(selected);
    const getFrame = () => isStatic() ? fixed.frame(selected) : interactive ? interactive.frame(index) : experiment!.frame(index, selected as ExperimentLayer);
    let field = await getFrame();
    const population = () => isStatic() ? fixed.population(selected) : selected === "coverage" ? [0, 0, 1, 1] : selected === "obduction_gamma" ? experiment!.data.manifest.obductionGammaPopulation! : selected === "response" ? experiment!.data.manifest.responsePopulation ?? [-1, 0, 1] : interactive ? [-3, -2, -1, 0, 1, 2, 3] : experiment!.data.population(selected as "model" | "era5" | "difference" | "depth");
    const viewer = createViewer("globe"), layer = new GridLayer(viewer, grid, field, population()), tooltip = new Tooltip(element("tooltip"));
    let hovered: {
        cell: GridCell;
        x: number;
        y: number;
    } | null = null;
    const refreshTooltip = () => { if (hovered)
        tooltip.show(hovered.cell, layer.getValue(hovered.cell), field, hovered.x, hovered.y);
    else
        tooltip.hide(); };
    const legend = new LayerLegend(element("legend"));
    const controls = new LayerControls(element("controls"), field.colorScale, (type, range) => { layer.setColorScale(type, range); legend.show(field, layer.getColorScale()); refreshTooltip(); });
    const picking = new GridPicking(viewer, layer, (cell, x, y) => { hovered = cell ? { cell, x, y } : null; refreshTooltip(); });
    let playback: PlaybackController | undefined, playbackControls: PlaybackControls | undefined;
    const dates = () => interactive?.manifest ?? experiment!.data.manifest;
    const showFrame = async () => {
        const ticket = ++generation;
        try {
            const next = await getFrame();
            if (ticket !== generation || disposed)
                return;
            field = next;
            layer.setPopulation(population());
            layer.setField(field);
            controls.setType(field.colorScale, isFixedLayer() || selected === "response");
            element("dataset-name").textContent = field.name;
            element("description").textContent = field.description;
            element("badge").textContent = isStatic() ? "STATIC SCIENTIFIC DATASETS · 0.5° DISPLAY" : interactive ? "NATIVE DAMPING · 0.5° DISPLAY" : "0.5° INTERACTIVE PREVIEW";
            document.title = `SSTA Model · ${isStatic() ? "Static" : experiment?.entry.name ?? "Native damping"}`;
            element("experiment-metadata").textContent = isStatic() ? "Fixed fields · native diagnostics and preview support are labelled separately" : interactive ? interactive.manifest.name : `γ = ${experiment?.data.manifest.parameters?.gamma_w_m2_k} W m⁻² K⁻¹ · κ = ${experiment?.data.manifest.parameters?.kappa_m2_s} m²/s · ${experiment?.obduction ? "obduction only" : experiment?.data.manifest.parameters?.advection ? experiment?.data.manifest.parameters?.ekman_forcing === "pc" ? "mean + PC-reconstructed monthly Ekman advection" : "fixed mean advection" : "control"} · Jan 1979–Dec 1980 · coupling ≤7 days`;
            element("status").textContent = isStatic() ? `Static · ${grid.cells.length} unchanged display tiles · no monthly data loaded` : `${dates().months.length} monthly states · ${dates().frameLabels[index]}`;
            refreshTooltip();
        }
        catch (error) {
            playback?.pause();
            element("status").textContent = `Unable to load dataset: ${String(error)}`;
        }
    };
    const configurePlayback = () => {
        playback?.destroy();
        playbackControls?.destroy();
        playback = undefined;
        playbackControls = undefined;
        element("playback").replaceChildren();
        element("playback").hidden = isStatic();
        if (isStatic())
            return;
        const m = dates();
        index = Math.min(index, m.timestamps.length - 1);
        playback = new PlaybackController(m.timestamps.length, state => {
            if (index !== state.index) {
                index = state.index;
                void showFrame();
            }
            playbackControls!.show(state, m.timestamps[state.index], m.frameLabels[state.index]);
        });
        playbackControls = new PlaybackControls(element("playback"), m.timestamps.length, {
            toggle: () => { if (!isFixedLayer())
                playback!.getState().playing ? playback!.pause() : playback!.play(); },
            seek: next => { if (!isFixedLayer())
                playback!.seek(next); }, step: d => { if (!isFixedLayer())
                playback!.step(d); }, speed: s => { if (!isFixedLayer())
                playback!.setSpeed(s); },
        });
        playback.seek(index);
        playback.setHidden(document.hidden);
        playbackControls.setDisabled(isFixedLayer(), playback.getState());
    };
    const selector = element("comparison-layer") as HTMLSelectElement, experimentSelector = element("experiment") as HTMLSelectElement;
    const configureLayers = () => {
        selector.replaceChildren();
        const options = isStatic() ? fixed.manifest.fields.map(f => [f.id, f.name]) : interactive ? [["model", "Model SSTA"]] : [["model", "Model SSTA"], ["era5", "ERA5 SSTA"], ["difference", "Model − ERA5"], ["depth", "Mixed-layer depth H"], ...(experiment?.control ? [["response", "Model − matched control"]] : []), ...(experiment?.entry.coverageUrl ? [["coverage", "Process coverage"]] : []), ...(experiment?.entry.obductionGammaUrl ? [["obduction_gamma", "Equivalent obduction damping"]] : [])];
        for (const [value, name] of options) {
            const option = document.createElement("option");
            option.value = value;
            option.textContent = name;
            selector.append(option);
        }
        selector.value = selected;
        element("comparison-control").hidden = false;
    };
    const changeLayer = () => { selected = selector.value; if (isFixedLayer())
        playback?.pause(); if (playback)
        playbackControls?.setDisabled(isFixedLayer(), playback.getState()); void showFrame(); };
    selector.addEventListener("change", changeLayer);
    const selectExperiment = async () => {
        playback?.pause();
        generation++;
        const previous = experimentId;
        experimentSelector.disabled = true;
        try {
            const id = experimentSelector.value;
            const next = id === "static" || id === "native" ? null : await ExperimentData.load(catalogue.experiments.find(e => e.id === id)!, fixed);
            experiment = next;
            interactive = id === "native" ? nativeData : null;
            experimentId = id;
            selected = id === "static" ? "depth" : "model";
            index = 0;
            configureLayers();
            configurePlayback();
            await showFrame();
        }
        catch (error) {
            experimentSelector.value = previous;
            element("status").textContent = String(error);
        }
        finally {
            experimentSelector.disabled = false;
        }
    };
    experimentSelector.addEventListener("change", selectExperiment);
    const refreshCatalogue = async () => {
        catalogue = await loadCatalogue();
        if (disposed)
            return;
        // Server epoch is authoritative: replace, never merge stale entries.
        experimentSelector.replaceChildren(new Option("Static", "static"));
        for (const e of catalogue.experiments)
            experimentSelector.append(new Option(e.name, e.id));
        experimentSelector.value = experimentId;
    };
    void refreshCatalogue().catch(() => { experimentSelector.title = "Static works offline; start the local API to run simulations."; });
    const damping = new DampingControls(element("damping"), grid, async (data) => {
        nativeData = data;
        interactive = data;
        experiment = null;
        experimentId = "native";
        selected = "model";
        index = 0;
        experimentSelector.append(new Option(data.manifest.name, "native"));
        experimentSelector.value = "native";
        configureLayers();
        configurePlayback();
        await showFrame();
    }, { baseline: fixed, onComplete: async (next) => {
            if (disposed)
                return;
            await refreshCatalogue();
            if (!catalogue.experiments.some(e => e.id === next.entry.id)) {
                catalogue.experiments.push(next.entry);
                experimentSelector.append(new Option(next.entry.name, next.entry.id));
            }
            experiment = next;
            interactive = null;
            experimentId = next.entry.id;
            experimentSelector.value = experimentId;
            selected = "model";
            index = 0;
            configureLayers();
            configurePlayback();
            await showFrame();
        } });
    const visibility = () => playback?.setHidden(document.hidden);
    document.addEventListener("visibilitychange", visibility);
    configureLayers();
    configurePlayback();
    await showFrame();
    return () => { disposed = true; generation++; damping.destroy(); playback?.destroy(); playbackControls?.destroy(); controls.destroy(); picking.destroy(); layer.destroy(); viewer.destroy(); selector.removeEventListener("change", changeLayer); experimentSelector.removeEventListener("change", selectExperiment); document.removeEventListener("visibilitychange", visibility); };
}
bootstrap().then(dispose => { window.addEventListener("pagehide", dispose, { once: true }); if (import.meta.hot)
    import.meta.hot.dispose(dispose); }).catch(error => { console.error(error); element("status").textContent = String(error); });
