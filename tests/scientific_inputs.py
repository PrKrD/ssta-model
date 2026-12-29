"""Legacy external adapter, still covered by the E03a source contract."""

from ssta_model.qualification import MONTHS as MONTHS
from ssta_model.qualification import inputs as _inputs


def inputs(h, kernel):
    return _inputs(h, kernel)
