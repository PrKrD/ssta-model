"""Audit static coefficients and two short timestep cases, not a two-year run."""

from ssta_model.analysis.obduction_validation import audit
from ssta_model.paths import project_root

if __name__ == "__main__":
    audit(project_root())
