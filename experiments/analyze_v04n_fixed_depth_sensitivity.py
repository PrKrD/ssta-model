"""Analyze the frozen V04-N pair; never rerun the model."""

from pathlib import Path

from ssta_model.analysis.fixed_depth_response import analyze

if __name__ == "__main__":
    analyze(Path.cwd())
