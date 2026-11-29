"""Audit static coefficients and two short timestep cases, not a two-year run."""

from pathlib import Path

from ssta_model.analysis.obduction_validation import audit

if __name__ == "__main__":
    audit(Path(__file__).resolve().parents[1])
