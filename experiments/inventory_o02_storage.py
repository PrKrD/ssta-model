"""Read-only inventory of exactly the two directories authorized for O02."""

from ssta_model.analysis.storage import inventory
from ssta_model.boundary_consistency import write_json
from ssta_model.paths import project_root

if __name__ == "__main__":
    root = project_root()
    result = inventory([root, root.parent / "globetest"])
    write_json(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/storage_inventory.json",
        result,
    )
    print(
        {
            k: {
                n: v.get(n)
                for n in ["apparent_bytes", "allocated_bytes", "regular_files"]
            }
            for k, v in result["roots"].items()
        }
    )
