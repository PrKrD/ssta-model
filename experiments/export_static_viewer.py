"""Build fixed viewer layers from retained authoritative inputs; never run SST."""

from ssta_model.data.static_viewer import build_static
from ssta_model.paths import project_root

if __name__ == "__main__":
    result = build_static(project_root())
    print(
        f"Static: {len(result['grid']['cells'])} unchanged tiles; {len(result['fields'])} fields"
    )
