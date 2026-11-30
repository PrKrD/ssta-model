import "cesium/Build/Cesium/Widgets/widgets.css";
import "./style.css";
import { PaintDropData } from "./data/paintDrop";
import { ClearExperiments, selectionAfterClear } from "./ui/ClearExperiments";
import { loadStatic } from "./data/static";
import { ExperimentData, loadCatalogue, type Catalogue, type ExperimentLayer } from "./data/experiments";
import type { GridCell } from "./data/field";
import { GridLayer } from "./globe/GridLayer";
import { GridPicking } from "./globe/GridPicking";
import { createViewer } from "./globe/Viewer";
import { LayerControls } from "./ui/LayerControls";
import { sstInformation } from "./ui/ExperimentInfo";
import { LayerLegend } from "./ui/LayerLegend";
import { Tooltip } from "./ui/Tooltip";
import { DampingControls } from "./ui/DampingControls";
import { PlaybackController } from "./PlaybackController";
import { PlaybackControls } from "./ui/PlaybackControls";
function element(id: string): HTMLElement { const e = document.getElementById(id); if (!e)
    throw new Error(`Missing element: ${id}`); return e; }
async function bootstrap(): Promise<() => void> {
    const fixed = await loadStatic(), grid = fixed.manifest.grid;
    let experiment: ExperimentData | PaintDropData | null = null;
    let experimentId = "static", selected = "depth", index = 0, generation = 0, disposed = false;
    let catalogue: Catalogue = { experiments: [], responsePopulation: null };
    const isPaint = () => experiment instanceof PaintDropData;
    const isStatic = () => experimentId === "static";
    const isS02 = () => experiment instanceof ExperimentData && experiment.historicalTransport;
    const isFixedLayer = () => isStatic();
    const getFrame = () => isStatic() ? fixed.frame(selected) : experiment instanceof ExperimentData && isS02() ? experiment.frame(index, selected as ExperimentLayer) : experiment!.frame(index, "model");
    let field = await getFrame();
    const population = () => isStatic() ? fixed.population(selected) : experiment instanceof ExperimentData ? experiment.population(selected as ExperimentLayer) : experiment!.data.population();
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
    const controls = new LayerControls(element("controls"), field.colorScale, (type, range) => { layer.setColorScale(isPaint() ? "sequential" : type, isPaint() || isS02() ? {lower:0,upper:100} : range); legend.show(experiment instanceof ExperimentData && !isS02() ? { ...field, name: "Model SSTA" } : field, layer.getColorScale(), isPaint()); refreshTooltip(); });
    const picking = new GridPicking(viewer, layer, (cell, x, y) => { hovered = cell ? { cell, x, y } : null; refreshTooltip(); });
    let playback: PlaybackController | undefined, playbackControls: PlaybackControls | undefined;
    const dates = () => experiment!.data.manifest;
    const showFrame = async () => {
        const ticket = ++generation;
        try {
            const next = await getFrame();
            if (ticket !== generation || disposed)
                return;
            field = next;
            layer.setPopulation(population());
            layer.setField(field);
            controls.setFixedRange(isPaint() || isS02());
            controls.setType(field.colorScale, true);
            const summary = experiment instanceof ExperimentData && !isStatic()
                ? sstInformation(experiment.entry.name, experiment.data.manifest) : null;
            element("dataset-name").textContent = summary?.title ?? field.name;
            element("description").hidden = summary !== null;
            element("description").textContent = summary ? "" : field.description;
            element("badge").hidden = summary !== null;
            element("badge").textContent = isStatic() ? "STATIC SCIENTIFIC DATASETS · 0.5° DISPLAY" : "SYNTHETIC ANOMALY · HORIZONTAL ADVECTION ONLY · FIVE-YEAR SIMULATION";
            document.title = `SSTA Model · ${isStatic() ? "Static" : paintCollection() ? `📌 Paint Drops · ${experiment?.entry.name}` : experiment?.entry.name ?? "Model SSTA"}`;
            element("experiment-metadata").classList.toggle("sst-summary", summary !== null);
            element("experiment-metadata").textContent = summary?.metadata ?? (isStatic()
                ? "Source-derived diagnostics on the 0.5° viewer grid; preview support labelled separately"
                : experiment instanceof PaintDropData ? experiment.metadataLabel : "");
            element("status").textContent = isStatic() ? `Static · ${grid.cells.length} unchanged display tiles · no monthly data loaded` : `${dates().timestamps.length} ${isPaint() ? "snapshots" : "monthly states"} · ${isS02() ? field.timeLabel : dates().frameLabels[index]}`;
            refreshTooltip();
        }
        catch (error) {
            if (ticket !== generation || disposed) return;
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
    const paintCollection = () => {
        const entry = catalogue.experiments.find(e => e.id === experimentId);
        return entry?.kind === "paint-drop-collection" ? entry : null;
    };
    const configureLayers = () => {
        selector.replaceChildren();
        const options = isStatic() ? fixed.visibleFields().map(f => [f.id, f.name]) : isS02() ? [["model","Model anomaly"],["era5","ERA5 anomaly"],["baseline_difference","Difference from baseline"],["difference","Difference from ERA5"],["advection","Advection tendency"],["obduction","Obduction tendency"]] : paintCollection()?.datasets.map(e => [e.id, e.name]) ?? [["model", "Model SSTA"]];
        for (const [value, name] of options) {
            const option = document.createElement("option");
            option.value = value;
            option.textContent = name;
            selector.append(option);
        }
        selector.value = selected;
        element("comparison-control").hidden = !isStatic() && !paintCollection() && !isS02();
    };
    const changeLayer = async () => {
        const previous = selected;
        playback?.pause();
        generation++;
        selector.disabled = true;
        experimentSelector.disabled = true;
        try {
            const collection = paintCollection();
            if (collection) {
                const entry = collection.datasets.find(e => e.id === selector.value);
                if (!entry) throw new Error("Unknown paint-drop dataset");
                const next = await PaintDropData.load(entry, fixed);
                experiment = next;
                selected = entry.id;
                index = 0;
                configurePlayback();
            } else selected = selector.value;
            await showFrame();
        } catch (error) {
            selector.value = previous;
            element("status").textContent = String(error);
        } finally {
            selector.disabled = false;
            experimentSelector.disabled = false;
        }
    };
    selector.addEventListener("change", changeLayer);
    const selectExperiment = async () => {
        playback?.pause();
        generation++;
        const previous = experimentId;
        experimentSelector.disabled = true;
        selector.disabled = true;
        try {
            const id = experimentSelector.value;
            const entry = catalogue.experiments.find(e => e.id === id);
            const dataset = entry?.kind === "paint-drop-collection" ? entry.datasets[0] : entry;
            const next = id === "static" ? null : dataset?.kind === "paint-drop" ? await PaintDropData.load(dataset, fixed) : await ExperimentData.load(dataset!, fixed);
            const compatible = next instanceof ExperimentData && experiment instanceof ExperimentData && (next.historicalTransport || experiment.historicalTransport) && JSON.stringify(next.data.manifest.timestamps) === JSON.stringify(experiment.data.manifest.timestamps);
            const previousLayer = selected;
            const retainLayer = compatible && next.historicalTransport && experiment instanceof ExperimentData && experiment.historicalTransport;
            experiment = next;
            experimentId = id;
            selected = retainLayer ? previousLayer : id === "static" ? "depth" : entry?.kind === "paint-drop-collection" ? dataset!.id : "model";
            if (!compatible) index = 0;
            configureLayers();
            configurePlayback();
            await showFrame();
            if (next instanceof ExperimentData && !next.historicalTransport) controls.resetRange();
        }
        catch (error) {
            experimentSelector.value = previous;
            element("status").textContent = String(error);
        }
        finally {
            experimentSelector.disabled = false;
            selector.disabled = false;
        }
    };
    experimentSelector.addEventListener("change", selectExperiment);
    const refreshCatalogue = async () => {
        catalogue = await loadCatalogue();
        if (disposed)
            return;
        // Server epoch is authoritative: replace, never merge stale entries.
        experimentSelector.replaceChildren(new Option("📌 Static", "static"));
        for (const e of catalogue.experiments)
            experimentSelector.append(new Option(e.name, e.id));
        experimentSelector.value = experimentId;
    };
    void refreshCatalogue().catch(() => { experimentSelector.title = "Static works offline; start the local API to run simulations."; });
    const damping = new DampingControls(element("damping"), fixed, async (next) => {
            if (disposed)
                return;
            await refreshCatalogue();
            if (!catalogue.experiments.some(e => e.id === next.entry.id)) {
                catalogue.experiments.push(next.entry);
                experimentSelector.append(new Option(next.entry.name, next.entry.id));
            }
            experiment = next;
            experimentId = next.entry.id;
            experimentSelector.value = experimentId;
            selected = "model";
            index = 0;
            configureLayers();
            configurePlayback();
            await showFrame();
            controls.resetRange();
        });
    const clear = new ClearExperiments(element("clear-experiments") as HTMLButtonElement, element("clear-status"), async removed => {
        const nextSelection = selectionAfterClear(experimentId, removed);
        if (nextSelection !== experimentId) { experimentSelector.value = nextSelection; await selectExperiment(); }
        await refreshCatalogue();
    });
    const visibility = () => playback?.setHidden(document.hidden);
    document.addEventListener("visibilitychange", visibility);
    configureLayers();
    configurePlayback();
    await showFrame();
    return () => { disposed = true; generation++; damping.destroy(); clear.destroy(); playback?.destroy(); playbackControls?.destroy(); controls.destroy(); picking.destroy(); layer.destroy(); viewer.destroy(); selector.removeEventListener("change", changeLayer); experimentSelector.removeEventListener("change", selectExperiment); document.removeEventListener("visibilitychange", visibility); };
}
bootstrap().then(dispose => { window.addEventListener("pagehide", dispose, { once: true }); if (import.meta.hot)
    import.meta.hot.dispose(dispose); }).catch(error => { console.error(error); element("status").textContent = String(error); });
