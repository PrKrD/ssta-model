"""S04: three fixed empirical blends, using the existing S02 integration path."""

import json
import subprocess
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.historical_transport_audit import DESTINATION as S03
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import cache_identity
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import (
    integrate,
    load_context,
    verify_records,
)
from ssta_model.historical_transport import (
    settings as s02_settings,
)

DESTINATION = "runs/scientific_analysis/s04_blended_advection"
CONFIG = "configs/s04_blended_advection.toml"


def settings(root, variant=None, *, alpha=None):
    p = s02_settings(Path(root), "a")
    if variant is not None:
        entry = tomllib.loads((Path(root) / CONFIG).read_text())["experiments"][variant]
        alpha = entry["alpha"]
        if alpha != {"a": 0.1, "b": 0.25, "c": 0.5}[variant]:
            raise ValueError("S04 matrix differs from the approved weights")
        name = entry["name"]
    else:
        name = f"S04 bounded endpoint alpha={alpha}"
    if type(alpha) not in (int, float) or not np.isfinite(alpha) or not 0 <= alpha <= 1:
        raise ValueError("Invalid historical advection weight")
    return {
        **p,
        "name": name,
        "mode": "s04",
        "advection_source": "blended",
        "obduction_source": "model",
        "historical_advection_weight": float(alpha),
        "prognostic_advection_weight": 1 - float(alpha),
        "paired_interpretation": "Physical volume geometry unchanged; horizontal-temperature blend does not preserve the full single-tracer paired identity",
    }


def gate(root):
    report = json.loads((root / S03 / "provenance.json").read_text())
    if not report["s04_gate"].startswith("passed:"):
        raise ValueError("S03 gate does not permit S04")
    verify_records(root / S03, report["products"])
    verify_records(root, report["protected_before"])
    if not (root / "docs/s03_historical_transport_audit.md").is_file():
        raise ValueError("Complete the S03 findings document before S04")
    return report


def preflight_message(variant, hemisphere, sensitivity):
    """Report domain RMS and the largest local timestep difference together."""
    return (
        f"S04-{variant.upper()} {hemisphere} preflight "
        f"RMS {sensitivity['rms_3_minus_1_day_K']:.6f} K; "
        "maximum absolute local difference "
        f"{sensitivity['maximum_absolute_difference_K']:.6f} K"
    )


def preflight(root, context):
    result = {
        "s03_provenance_sha256": checksum(root / S03 / "provenance.json"),
        "configuration_sha256": checksum(root / CONFIG),
        "endpoints": {},
        "sensitivity": {},
        "code_sha256": {
            str(p.relative_to(root)): checksum(p)
            for p in [
                Path(__file__).resolve(),
                root / "src/ssta_model/historical_transport.py",
                root / "src/ssta_model/core/preview.py",
                root / "src/ssta_model/core/coupling.py",
                root / "src/ssta_model/core/weighted_advection.py",
            ]
        },
    }
    for h, item in context["hemispheres"].items():
        for alpha in [0.0, 1.0]:
            state, budget = integrate(context, settings(root, alpha=alpha), h, months=2)
            if alpha == 0:
                reference = item["baseline"].sst_anomaly.values[:3]
            else:
                with xr.open_dataset(
                    root / f"runs/pinned_experiments/s02_a/model/{h}.nc"
                ) as ds:
                    reference = ds.sst_anomaly.values[:3]
            np.testing.assert_allclose(
                state, reference, rtol=1e-12, atol=1e-12, equal_nan=True
            )
            result["endpoints"][h + "_" + str(alpha)] = {
                "bitwise_equal": bool(np.array_equal(state, reference, equal_nan=True)),
                "maximum_absolute_error_K": float(np.nanmax(abs(state - reference))),
            }
        for variant in "abc":
            p = settings(root, variant)
            three, b = integrate(context, p, h, months=2)
            one, _ = integrate(context, p, h, days=1, months=2)
            use = item["data"]["active"]
            w = item["data"]["area"][use]
            d = three[-1, use] - one[-1, use]
            result["sensitivity"][variant + "_" + h] = {
                "rms_3_minus_1_day_K": float(np.sqrt(np.average(d * d, weights=w))),
                "maximum_absolute_difference_K": float(abs(d).max()),
                "budgets": b,
            }
            print(
                preflight_message(variant, h, result["sensitivity"][variant + "_" + h]),
                flush=True,
            )
    return result


def run(root, *, preflight_only=False):
    root = Path(root)
    output = root / DESTINATION
    report = gate(root)
    if any((root / f"runs/pinned_experiments/s04_{v}").exists() for v in "abc"):
        raise FileExistsError(
            "Protected S04 package exists; refusing all reruns/overwrites"
        )
    context = load_context(root)
    if (output / "preflight.json").exists():
        pre = json.loads((output / "preflight.json").read_text())
        verify_records(root, pre["code_sha256"])
        if pre["configuration_sha256"] != checksum(root / CONFIG) or pre[
            "s03_provenance_sha256"
        ] != checksum(root / S03 / "provenance.json"):
            raise ValueError("S04 preflight definition changed")
    else:
        pre = preflight(root, context)
        output.mkdir(parents=True, exist_ok=True)
        (output / "preflight.json").write_text(
            json.dumps(pre, indent=2, allow_nan=False)
        )
    if preflight_only:
        return pre
    for variant in "abc":
        p = settings(root, variant)
        folder = root / f"runs/pinned_experiments/s04_{variant}"
        (folder / "model").mkdir(parents=True)
        identity = cache_identity(
            {
                "settings": p,
                "code_sha256": pre["code_sha256"],
                "s03": pre["s03_provenance_sha256"],
                "s01": context["s01_provenance_sha256"],
            }
        )
        budgets = {}
        for h, item in context["hemispheres"].items():
            print(f"Integrating S04-{variant.upper()} {h}", flush=True)
            state, b = integrate(context, p, h)
            original = json.loads(
                (root / "runs/pinned_experiments/s02_a/budgets.json").read_text()
            )[h]
            for i, record in enumerate(b):
                target = (
                    p["historical_advection_weight"]
                    * original[i]["prescribed_advection_J"]
                )
                if (
                    abs(record["prescribed_advection_J"] - target) / max(abs(target), 1)
                    > 1e-12
                ):
                    raise ValueError(
                        "Weighted historical energy does not equal alpha times the original source energy"
                    )
            budgets[h] = b
            ds = xr.Dataset(
                {
                    "sst_anomaly": (("time", "latitude", "longitude"), state),
                    **{
                        k: (
                            ("latitude", "longitude"),
                            item["data"][k].astype("i1")
                            if k in ["core", "active"]
                            else item["data"][k],
                        )
                        for k in ["H", "area", "active", "core"]
                    },
                },
                coords={
                    "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
                    "month": ("time", BASELINE_MONTHS.astype(str)),
                    "latitude": item["data"]["latitude"],
                    "longitude": item["data"]["longitude"],
                },
                attrs={
                    "parameters_json": json.dumps(p),
                    "identity": identity,
                    "interpretation": "Empirical temperature-tendency blend, physical volume graph and full obduction unchanged",
                },
            )
            ds.sst_anomaly.attrs["units"] = "K"
            ds.H.attrs["units"] = "m"
            ds.area.attrs["units"] = "m2"
            ds.to_netcdf(
                folder / f"model/{h}.nc",
                encoding={"sst_anomaly": {"zlib": True, "complevel": 4}},
            )
        (folder / "configuration.json").write_text(json.dumps(p, indent=2))
        (folder / "budgets.json").write_text(
            json.dumps(budgets, indent=2, allow_nan=False)
        )
        provenance = {
            "identity": identity,
            "parameters": p,
            "s03_gate": pre["s03_provenance_sha256"],
            "s01_provenance_sha256": context["s01_provenance_sha256"],
            "preflight": pre,
            "git_parent": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "code_sha256": pre["code_sha256"],
            "baseline_integrity_sha256": checksum(
                context["baseline"] / "integrity.json"
            ),
            "s02_a_integrity_sha256": checksum(
                root / "runs/pinned_experiments/s02_a/integrity.json"
            ),
        }
        (folder / "provenance.json").write_text(json.dumps(provenance, indent=2))
    verify_records(root, report["protected_before"])
    return context
