"""Bounded two-month validation; never starts a new native experiment."""

from ssta_model.analysis.preview_validation import validate
from ssta_model.paths import project_root

if __name__ == "__main__":
    validate(project_root())
