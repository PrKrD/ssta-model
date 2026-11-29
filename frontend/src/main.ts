import "cesium/Build/Cesium/Widgets/widgets.css";
import "./style.css";
import { loadComparison, isDepthLayer } from "./data/comparison";
import type { ComparisonLayer } from "./data/comparison";
import type { GridCell } from "./data/field";
import { GridLayer } from "./globe/GridLayer";
import { GridPicking } from "./globe/GridPicking";
import { createViewer } from "./globe/Viewer";
import { LayerControls } from "./ui/LayerControls";
import { LayerLegend } from "./ui/LayerLegend";
import { Tooltip } from "./ui/Tooltip";
import { PlaybackController } from "./PlaybackController";
import { PlaybackControls } from "./ui/PlaybackControls";
import { DampingControls } from "./ui/DampingControls";
import type { InteractiveData } from "./data/interactive";
import { ExperimentData, loadCatalogue, type ExperimentLayer, type Catalogue } from "./data/experiments";

function element(id: string): HTMLElement {
  const found = document.getElementById(id);
  if (!found) throw new Error(`Missing element: ${id}`);
  return found;
}

async function bootstrap(): Promise<() => void> {
  const historical = await loadComparison();
  let comparison = historical;
  let experiment: ExperimentData | null = null;
  let experimentId = "baseline";
  let catalogue: Catalogue | null = null;
  const grid = comparison.manifest.grid;
  let interactive: InteractiveData | null = null;
  let selected: ExperimentLayer | "interactive" = "model";
  const times = () => selected === "interactive" ? interactive!.manifest.timestamps : comparison.manifest.timestamps;
  const labels = () => selected === "interactive" ? interactive!.manifest.frameLabels : comparison.manifest.frameLabels;
  const isStatic = () => selected === "coverage" || selected === "obduction_gamma" || (selected !== "interactive" && selected !== "response" && isDepthLayer(selected));
  const getFrame = (i: number) => selected === "interactive" ? interactive!.frame(i) : experiment ? experiment.frame(i, selected) : comparison.frame(i, selected as ComparisonLayer);
  // Retain the historical SSTA limits so damping runs remain visually comparable.
  const population = () => selected === "coverage" ? [0,0,1,1] : selected === "obduction_gamma" ? experiment!.data.manifest.obductionGammaPopulation! : selected === "response" ? catalogue?.responsePopulation ?? experiment?.data.manifest.responsePopulation ?? [-1,0,1] : historical.population(selected === "interactive" ? "model" : selected);
  let field = await getFrame(0);
  let index = 0;
  element("description").textContent = field.description;
  element("badge").textContent = "SST ANOMALY MODEL · 0.5°";
  element("dataset-name").textContent = field.name;
  document.title = "SSTA Model · SST anomalies";
  const viewer = createViewer("globe");
  const layer = new GridLayer(viewer, grid, field, population());
  const tooltip = new Tooltip(element("tooltip"));
  let hovered: { cell: GridCell; x: number; y: number } | null = null;
  const refreshTooltip = () => {
    if (hovered) tooltip.show(hovered.cell, layer.getValue(hovered.cell), field, hovered.x, hovered.y);
    else tooltip.hide();
  };
  const legend = new LayerLegend(element("legend"));
  const controls = new LayerControls(element("controls"), field.colorScale, (type, range) => {
    layer.setColorScale(type, range);
    legend.show(field, layer.getColorScale());
    refreshTooltip();
  });
  const picking = new GridPicking(viewer, layer, (cell, x, y) => {
    hovered = cell ? { cell, x, y } : null;
    refreshTooltip();
  });
  const status = () => {
    element("status").textContent = isStatic()
      ? `${selected === "coverage" ? "Coverage" : selected === "obduction_gamma" ? "Obduction coefficient" : "H"} is fixed · playback paused · selected month ${comparison.manifest.months[index]} preserved`
      : `0.5° common-ocean spatial aggregates · ${grid.cells.length} cells · ${times().length} months · fixed colour limits`;
  };
  let generation = 0;
  let displayedKey = `${experimentId}:${selected}`;
  const showFrame = async () => {
    const ticket = ++generation;
    element("status").textContent = `Loading ${labels()[index]}…`;
    try {
      const next = await getFrame(index);
      if (ticket !== generation) return;
      field = next;
      const changedLayer = displayedKey !== `${experimentId}:${selected}`;
      if (changedLayer) layer.setPopulation(population());
      layer.setField(field);
      element("dataset-name").textContent = field.name;
      element("badge").textContent = experiment?.obduction ? "0.5° OBDUCTION-ONLY PREVIEW" : experimentId.startsWith("preview_") ? "0.5° INTERACTIVE PREVIEW" : selected === "interactive" ? "INTERACTIVE DAMPING · 0.5°" : experiment ? "GLOBAL ADVECTION EXPERIMENT · 0.5°" : "SST ANOMALY MODEL · 0.5°";
      document.title = selected === "interactive" ? "SSTA Model · Interactive damping" : experiment ? `SSTA Model · ${experiment.entry.name}` : "SSTA Model · SST anomalies";
      if (changedLayer) controls.setType(field.colorScale, isStatic() || selected === "response");
      else legend.show(field, layer.getColorScale());
      element("description").textContent = field.description;
      displayedKey = `${experimentId}:${selected}`;
      refreshTooltip();
      status();
    } catch (error) {
      if (ticket !== generation) return;
      playback.pause();
      element("status").textContent = `Unable to load comparison month: ${String(error)}`;
    }
  };
  let playback: PlaybackController;
  let playbackControls: PlaybackControls;
  const configurePlayback = (next: number) => {
    playback?.destroy();
    playbackControls?.destroy();
    index = Math.min(next, times().length - 1);
    playback = new PlaybackController(times().length, state => {
      if (index !== state.index) { index = state.index; void showFrame(); }
      playbackControls.show(state, times()[state.index], labels()[state.index]);
    });
    playbackControls = new PlaybackControls(element("playback"), times().length, {
      toggle: () => { if (!isStatic()) playback.getState().playing ? playback.pause() : playback.play(); },
      seek: next => { if (!isStatic()) playback.seek(next); },
      step: direction => { if (!isStatic()) playback.step(direction); },
      speed: speed => { if (!isStatic()) playback.setSpeed(speed); },
    });
    playback.seek(index);
    playback.setHidden(document.hidden);
    playbackControls.setDisabled(isStatic(), playback.getState());
  };
  configurePlayback(0);
  const selector = element("comparison-layer") as HTMLSelectElement;
  element("comparison-control").hidden = false;
  let historicalIndex = 0;
  let interactiveIndex = 0;
  const changeLayer = () => {
    const wasInteractive = selected === "interactive";
    if (wasInteractive) interactiveIndex = index; else historicalIndex = index;
    selected = selector.value as ExperimentLayer | "interactive";
    if (wasInteractive !== (selected === "interactive")) configurePlayback(selected === "interactive" ? interactiveIndex : historicalIndex);
    if (isStatic()) playback.pause();
    playbackControls.setDisabled(isStatic(), playback.getState());
    void showFrame();
  };
  selector.addEventListener("change", changeLayer);
  let disposed = false;
  const experimentSelector = element("experiment") as HTMLSelectElement;
  const experimentIndices = new Map<string, number>();
  const responseOption = document.createElement("option");
  responseOption.value = "response"; responseOption.textContent = "Advection response — model − matched control";
  const coverageOption = document.createElement("option");
  coverageOption.value = "coverage"; coverageOption.textContent = "MUSCL core coverage";
  const coefficientOption=document.createElement("option");coefficientOption.value="obduction_gamma";coefficientOption.textContent="Equivalent obduction damping γ_obd";
  const updateExperimentOptions = () => {
    responseOption.remove(); coverageOption.remove();coefficientOption.remove();
    responseOption.textContent=experiment?.obduction ? "Obduction response — model − matched control" : "Advection response — model − matched control";
    coverageOption.textContent=experiment?.obduction ? "Obduction-supported area" : "MUSCL core coverage";
    if (experiment?.control) selector.append(responseOption);
    if (experiment?.entry.coverageUrl) selector.append(coverageOption);
    if (experiment?.entry.obductionGammaUrl) selector.append(coefficientOption);
  };
  const changeExperiment = async () => {
    playback.pause();
    generation++;
    const previous = experimentId;
    const month = comparison.manifest.months[index];
    experimentIndices.set(previous,index);
    experimentSelector.disabled = true;
    try {
      const id = experimentSelector.value;
      const entry = catalogue?.experiments.find(e => e.id === id);
      const next = id === "baseline" ? null : await ExperimentData.load(entry!,historical);
      experiment = next;
      comparison = next?.data ?? historical;
      experimentId = id;
      element("damping").hidden = experiment !== null && !id.startsWith("preview_");
      selected = "model"; selector.value = selected;
      updateExperimentOptions();
      const matching = comparison.manifest.months.indexOf(month);
      configurePlayback(experimentIndices.get(id) ?? (matching < 0 ? 0 : matching));
      historicalIndex = index;
      await showFrame();
    } catch (error) {
      experimentSelector.value = previous;
      element("status").textContent = `Unable to load experiment: ${String(error)}`;
    } finally { experimentSelector.disabled = false; }
  };
  experimentSelector.addEventListener("change",changeExperiment);
  void loadCatalogue().then(data => {
    if (disposed) return;
    catalogue = data;
    for (const entry of data.experiments) {
      const option = document.createElement("option"); option.value = entry.id; option.textContent = entry.name;
      experimentSelector.append(option);
    }
  }).catch(() => { experimentSelector.title = "Start the local API to select experimental exports; the baseline works without it."; });
  const damping = new DampingControls(element("damping"), grid, async data => {
    await data.frame(0);
    if (disposed) return;
    if (selected !== "interactive") historicalIndex = index;
    interactive = data;
    experimentIndices.set(experimentId,index);
    experiment = null; experimentId = "baseline"; comparison = historical;
    experimentSelector.value = "baseline"; element("damping").hidden = false; updateExperimentOptions();
    let option = selector.querySelector<HTMLOptionElement>('option[value="interactive"]');
    if (!option) {option = document.createElement("option"); option.value = "interactive"; selector.append(option);}
    option.textContent = data.manifest.name;
    selected = "interactive";
    selector.value = selected;
    interactiveIndex = 0;
    configurePlayback(0);
    await showFrame();
  }, {baseline: historical, onComplete: async next => {
    if (disposed) return;
    catalogue ??= {experiments:[],responsePopulation:null};
    catalogue.experiments.push(next.entry);
    const option=document.createElement("option");option.value=next.entry.id;option.textContent=next.entry.name;experimentSelector.append(option);
    experiment=next;comparison=next.data;experimentId=next.entry.id;experimentSelector.value=experimentId;
    selected="model";selector.value=selected;updateExperimentOptions();configurePlayback(0);await showFrame();
  }});
  const visibility = () => playback.setHidden(document.hidden);
  document.addEventListener("visibilitychange", visibility);
  visibility();
  status();
  return () => {
    disposed = true;
    generation++;
    damping.destroy();
    selector.removeEventListener("change", changeLayer);
    experimentSelector.removeEventListener("change",changeExperiment);
    document.removeEventListener("visibilitychange", visibility);
    playback.destroy();
    playbackControls.destroy();
    controls.destroy();
    picking.destroy();
    layer.destroy();
    viewer.destroy();
  };
}

bootstrap().then((dispose) => {
  window.addEventListener("pagehide", dispose, { once: true });
  if (import.meta.hot) import.meta.hot.dispose(() => {
    window.removeEventListener("pagehide", dispose);
    dispose();
  });
}).catch((error) => {
  console.error(error);
  element("status").textContent = `Unable to load the historical comparison: ${String(error)}. Generate assets with python experiments/export_historical_viewer.py.`;
});
