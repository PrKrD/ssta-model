"""Omitted-argument behaviour for pre-admission monthly callers only.

Keep these imports local: each historical route supplies a different subset
of calendar, settings, locations and heating. Do not initialize other routes.
"""


def calendar():
    from ssta_model.data.preview_history import BASELINE_MONTHS

    return BASELINE_MONTHS


def parameters(root):
    from ssta_model.baseline_sst import configuration

    return configuration(root)[1]


def locations(root, hemisphere):
    from ssta_model.targeted_convergence import OLD, read

    return read(root / OLD / f"{hemisphere}_locations.json")


def heating(context, item, hemisphere, index):
    from ssta_model.numerical_convergence import forcing

    atmosphere = forcing(context, hemisphere, index)
    ekman = item["baseline"].ekman_mean_gradient_forcing.values[index]
    return atmosphere, ekman
