"""Write independent S05 source and bounded-preflight diagnostics, without stepping."""

from ssta_model.analysis.boundary_consistency import analyse
from ssta_model.paths import project_root

if __name__ == "__main__":
    analyse(project_root())
