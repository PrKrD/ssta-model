"""Bounded V04-M depth comparison helpers; never advances a model state."""

import numpy as np

from ssta_model.analysis.modern_circulation import weighted_stats


def depth_comparison(reference, alternative, area, active):
    """Keep original groups/weights; separately record finite-positive support."""
    reference, alternative, area = map(np.asarray, (reference, alternative, area))
    valid = np.isfinite(reference) & (reference > 0)
    other = np.isfinite(alternative) & (alternative > 0)
    common = np.asarray(active, bool) & valid & other
    groups = {
        "all": common,
        "shallow": common & (reference < 50),
        "intermediate": common & (reference >= 50) & (reference < 150),
        "deep": common & (reference >= 150),
    }
    delta = alternative - reference
    result = {
        "support_lost_original_active_cells": int(np.sum(active & valid & ~other)),
        "finite_support_gained_inactive_cells": int(np.sum(~active & ~valid & other)),
        "groups": {},
    }
    for name, mask in groups.items():
        result["groups"][name] = {
            weight: {
                "difference_m": weighted_stats(delta, w, mask),
                "relative_difference": weighted_stats(delta / reference, w, mask),
                "inverse_H_relative_change": weighted_stats(
                    reference / alternative - 1, w, mask
                ),
            }
            for weight, w in [("area", area), ("original_volume", area * reference)]
        }
    before = np.digitize(reference, [50, 150])
    after = np.digitize(alternative, [50, 150])
    result["original_to_alternative_class_transition_area_m2"] = [
        [float(area[common & (before == i) & (after == j)].sum()) for j in range(3)]
        for i in range(3)
    ]
    for group in result["groups"].values():
        for weight, metrics in group.items():
            for metric in metrics.values():
                if "area_m2" in metric:
                    metric[
                        "weight_sum_m3"
                        if weight == "original_volume"
                        else "weight_sum_m2"
                    ] = metric.pop("area_m2")
    return result


def slab_transfer(H, frequency, gamma=16.072239642825945, rho_cp=1025 * 3990):
    """Complex K/(W m-2) response; frequency is cycles per second."""
    return 1 / (gamma + 2j * np.pi * np.asarray(frequency) * rho_cp * H)
