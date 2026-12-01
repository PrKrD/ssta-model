"""Assess completed N03 trajectories once, without running simulations."""

from ssta_model.analysis.refined_baseline import analyse
from ssta_model.paths import project_root

if __name__ == "__main__":
    analyse(project_root())
