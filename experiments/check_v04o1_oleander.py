"""Inspect supplied Oleander coverage without modelling or data acquisition."""

from pathlib import Path

from ssta_model.analysis.oleander_eligibility import run

if __name__ == "__main__":
    run(Path.cwd())
