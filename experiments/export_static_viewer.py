"""Build fixed viewer layers from retained authoritative inputs; never run SST."""

from pathlib import Path

from ssta_model.data.static_viewer import build_static

if __name__ == "__main__":
    result = build_static(Path(__file__).resolve().parents[1])
    print(
        f"Static: {len(result['grid']['cells'])} unchanged tiles; {len(result['fields'])} fields"
    )
