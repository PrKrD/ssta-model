"""Publish verified N03 once using existing protected Cesium infrastructure."""

from ssta_model.data.refined_baseline_display import publish
from ssta_model.paths import project_root

if __name__ == "__main__":
    publish(project_root())
