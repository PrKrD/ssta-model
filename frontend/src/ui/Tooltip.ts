import type { GridCell, NumericalField } from "../data/field";

export class Tooltip {
  constructor(private element: HTMLElement) {}

  show(cell: GridCell, value: number | null, field: NumericalField, x: number, y: number): void {
    const latitude = (cell.south + cell.north) / 2;
    const longitude = (cell.west + cell.east) / 2;
    this.element.textContent = [
      `Cell: ${cell.id}`,
      `Centre: ${latitude.toFixed(2)}° N, ${longitude.toFixed(2)}° E`,
      `Latitude bounds: ${cell.south}° to ${cell.north}°`,
      `Longitude bounds: ${cell.west}° to ${cell.east}°`,
      `${field.name}: ${value === null ? "Missing data" : `${field.valuePrecision==="float64" ? String(value) : value.toPrecision(5)} ${field.units}`}`,
      ...(field.units !== "m" && (field.description?.toLowerCase().includes("preview") || field.name.includes("interactive preview") || field.timeLabel?.startsWith("Day "))
        ? ["Preview values use wet-footprint overlap onto this display tile; only supported ocean contributes"]
        : cell.nativeCellCount !== undefined ? [`Spatial aggregate · ${cell.nativeCellCount} source H-grid cells in tile; only finite supported values contribute`] : []),
      ...(field.timeLabel?.startsWith("Static scientific") ? [field.description, value === null ? "Support: unavailable (never interpreted as zero)" : field.units === "fraction" ? `Support/area fraction: ${(100*value).toFixed(2)}%; see field definition for denominator` : "Support: finite scientific value; colour saturation does not change it"] : []),
      ...(field.cellNotes?.[cell.id] ? [field.cellNotes[cell.id]] : []),
      ...(field.timeLabel ? [field.timeLabel] : []),
      ...(field.timestamp ? [`State timestamp: ${field.timestamp}`] : []),
    ].join("\n");
    this.element.hidden = false;
    const margin = 10;
    this.element.style.left = `${Math.max(margin, Math.min(x + 14, window.innerWidth - this.element.offsetWidth - margin))}px`;
    this.element.style.top = `${Math.max(margin, Math.min(y + 14, window.innerHeight - this.element.offsetHeight - margin))}px`;
  }

  hide(): void { this.element.hidden = true; }
}
