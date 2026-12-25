"""Prepare compact native-summed face bases from the original local stress fits."""

import json

from ssta_model.data.preview_cache import prepare_cache
from ssta_model.data.wind_stress import prepare_faces
from ssta_model.paths import project_root

if __name__ == "__main__":
    root = project_root()
    cache, base, _ = prepare_cache(root)
    folder, manifest = prepare_faces(root, cache, base["identity"])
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
        json.dumps(small, indent=2) + "\n"
    )
    print("Verified original local stress sources; prepared", folder)
