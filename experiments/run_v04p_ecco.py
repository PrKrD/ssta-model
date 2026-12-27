"""Run the frozen V04-P pilot from the repository root."""

from pathlib import Path

from ssta_model.analysis.ecco_fixed_layer import run

if __name__ == "__main__":
    run(Path.cwd())
