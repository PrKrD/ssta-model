"""Run the offline V04-O fixed-layer exchange diagnostic."""

from pathlib import Path

from ssta_model.analysis.vertical_exchange_adequacy import run

if __name__ == "__main__":
    run(Path.cwd())
