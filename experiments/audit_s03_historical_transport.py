"""Read-only S03 audit; never reruns baseline or S02 integrations."""

from ssta_model.analysis.historical_transport_audit import run
from ssta_model.paths import project_root

if __name__ == "__main__":
    run(project_root())
