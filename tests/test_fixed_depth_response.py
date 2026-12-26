import numpy as np

from ssta_model.analysis.fixed_depth_response import (
    scientific_metrics,
    temporal_correlation,
)


def test_paired_contrasts_and_process_variance_identity():
    rng = np.random.default_rng(42)
    area = np.linspace(1, 2, 12)
    names = ("B0", "N0", "B_control", "N_control", "Argo_B", "Argo_N")
    records = {name: rng.normal(size=(60, len(area))) for name in names}
    records["N0_original_operator"] = records["N0"].copy()
    increments = {
        name: np.diff(np.vstack([np.zeros((1, len(area))), values]), axis=0)[None, :]
        for name, values in records.items()
    }
    groups = {"global": np.ones(len(area), dtype=bool)}
    metrics, variance, allocations = scientific_metrics(
        records, increments, ["fixture"], area, groups
    )
    np.testing.assert_allclose(
        allocations["B0_to_N0"].sum(axis=0),
        variance["N0"] - variance["B0"],
        atol=2e-14,
    )
    assert len(metrics["global"]["compared"]) == 8
    assert metrics["global"]["model_alt_evaluation_operator_RMS_K"] == 0


def test_temporal_correlation_reports_constant_series_as_undefined():
    a = np.column_stack([np.arange(6.0), np.ones(6)])
    np.testing.assert_allclose(temporal_correlation(a, a), [1, np.nan])
