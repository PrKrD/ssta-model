"""Import original joint stress fits and prepare compact native-summed face bases."""

from pathlib import Path

from ssta_model.data.preview_cache import prepare_cache
from ssta_model.data.wind_stress import import_sources, prepare_faces
from ssta_model.paths import project_root

if __name__ == "__main__":
    root = project_root()
    provenance = import_sources(root, Path.home() / "Desktop/globetest")
    cache, base, _ = prepare_cache(root)
    folder, manifest = prepare_faces(root, cache, base["identity"])
    (root / "configs/pc_ekman_sources.json").write_text(
        __import__("json").dumps(provenance, indent=2) + "\n"
    )
    small = {
        key: manifest[key]
        for key in [
            "identity",
            "base_identity",
            "products",
            "hemispheres",
            "units",
            "support",
        ]
    }
    (root / "configs/pc_ekman_working_inputs.json").write_text(
        __import__("json").dumps(small, indent=2) + "\n"
    )
    print("Imported", provenance["total_source_bytes"], "bytes; prepared", folder)
