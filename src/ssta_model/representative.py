"""E03d and E04f policies and audits for the shared headless monthly loop."""

import numpy as np
import xarray as xr

from ssta_model import b_case as b
from ssta_model.accepted_history import atomic_json, file_records, recover_or_compute
from ssta_model.analysis.quadratic_temperature import quadratic_allocation
from ssta_model.analysis.refinement import comparison, scopes
from ssta_model.data.preview import aggregate, block_layout
from ssta_model.data.scientific import verified_products
from ssta_model.file_identity import digest
from ssta_model.monthly import PROCESSES, MonthlyRunner
from ssta_model.monthly_audit import REQUIRED, SOURCE_NAME, audit_case, endpoint, read
from ssta_model.prospective import HEMISPHERES, encode, resolve

# V01-G observation points (name and coordinates only, not its initial field).
SITES = {
    "north": [
        ["Canadian rapid obduction", 78.125, -90.375],
        ["Gulf Stream", 36.125, -73.875],
        ["Ordinary supported interior", 40.125, -39.875],
        ["Newly internalized E1 boundary", 55.625, -57.375],
    ],
    "south": [
        ["Antarctic native-extreme parent", -76.125, -52.375],
        ["Ordinary supported interior", -45.125, 60.125],
        ["Newly internalized E1 boundary", -55.125, -63.875],
    ],
}


def sites(data, h):
    result = []
    for name, lat, lon in SITES[h]:
        (y,) = np.flatnonzero(data["latitude"] == lat)
        (x,) = np.flatnonzero(data["longitude"] == lon % 360)
        if not data["active"][y, x]:
            raise ValueError("Inactive scientific sample")
        result.append(
            dict(name=name, row=int(y), column=int(x), latitude=lat, longitude=lon)
        )
    return result


def check_plan(a):
    if not __debug__:
        raise RuntimeError("Physical verification requires assertions")
    if (
        a.plan.portable
        or a.plan != resolve(a.root, a.plan.case("B0", "north").backend)
        or a.plan.months[:3] != ("2008-01", "2008-02", "2008-03")
        or len(a.plan.order) != 240
    ):
        raise ValueError("E03d requires the full authenticated real admission")


def calendar(annual):
    """January bracket followed by exactly two or twelve integrated months."""
    return tuple(map(str, np.datetime64("2008-01") + np.arange(13 if annual else 3)))


class ZeroIncoming:
    enabled = False
    identity = {"enabled": False, "policy": "B0 zero incoming anomaly"}

    def __init__(self, active, *, annual=False, intervals=None):
        self.intervals = intervals
        self.annual = annual
        self.active = active

    def __call__(self, index):
        if index not in range(
            1,
            self.intervals + 1
            if self.intervals is not None
            else 13
            if self.annual
            else 3,
        ):
            raise ValueError("Outside qualification")
        return {SOURCE_NAME: np.where(self.active, 0.0, np.nan)}


class BoundedMonth(MonthlyRunner):
    annual = False

    def _resolved(self, phase, backend):
        donor = self.prescribed_source_provider
        if (
            self.preflight_only
            or self.locations != sites(self.data, self.h)
            or (
                donor is not None
                if self.control
                else type(donor) is not ZeroIncoming
                or donor.active is not self.data["active"]
                or donor.enabled is not False
                or donor.annual != self.annual
            )
        ):
            raise ValueError("Changed real execution policy")
        return super()._resolved(phase, backend)

    def month(self, index, *args, **kwargs):
        stop = 2 if self.days == 0.25 else 13 if getattr(self, "annual", False) else 3
        if index not in range(1, stop):
            raise ValueError("Outside qualification")
        return super().month(index, *args, **kwargs)


class HistoricalMonth(MonthlyRunner):
    first_forcing_index = 1

    def _resolved(self, phase, backend):
        donor = self.prescribed_source_provider
        if (
            self.preflight_only
            or self.configuration_path != b.CONFIG
            or self.locations != sites(self.data, self.h)
            or (
                donor is not None
                if self.control
                else type(donor) is not ZeroIncoming
                or donor.active is not self.data["active"]
                or donor.enabled
                or donor.intervals != len(self.months) - 1
            )
        ):
            raise ValueError("Changed historical execution policy")
        return b.dated(
            b.resolve(self.root, phase, self.h, self.days, backend), self.months
        )


def real_runners(a, *, annual=False):
    check_plan(a)
    return _build(a, annual=annual, historical=False)


def historical_runners(a):
    plan = a.plan
    if plan.portable or plan != resolve(
        a.root, "native", member=plan.member, period=(plan.months[1], plan.months[-1])
    ):
        raise ValueError("Historical request differs from signed plan")
    return _build(a, annual=False, historical=True)


def _build(a, *, annual, historical):
    frozen = a.verify()
    rs = {}
    for h in HEMISPHERES:
        item, f = a.prepared[h]
        for label in ("L_control", "L0") if historical else ("L_control", "L0", "fine"):
            control = label == "L_control"
            phase = "control" if control else "B0"
            case = a.plan.case(phase, h)
            if label == "fine":
                case = b.resolve(a.root, phase, h, 0.25, case.backend)
            runner = HistoricalMonth if historical else BoundedMonth
            rs[label, h] = runner(
                a.root,
                {},
                item,
                h,
                control=control,
                days=case.days,
                configuration_path=b.CONFIG,
                forcing_provider=f,
                months=np.array(a.plan.months, dtype="datetime64[M]"),
                prescribed_source_provider=None
                if control
                else ZeroIncoming(
                    item["data"]["active"],
                    annual=annual and label != "fine",
                    intervals=len(a.plan.months) - 1 if historical else None,
                ),
                b_case=case,
                sites=sites(item["data"], h),
            )
            rs[label, h].annual = annual and label != "fine"
    return rs, frozen


def verify(folder, r, i, previous, cb, ca, frozen, *, evaluation=None):
    phase = "L_control" if r.control else "L0"
    execution = read(folder / "execution.json")
    label = (
        "refinement"
        if r.days == 0.25 and not getattr(evaluation, "primary_clock", False)
        else phase
    )
    if (
        execution["resolved_case"] != frozen["cases"][label + "/" + r.h]
        or execution["masked_advection"]
        != frozen["execution"]["inputs"][r.h]["operator"]
        or execution.get("prescribed_source_identity")
        != (None if r.control else ZeroIncoming.identity)
    ):
        raise ValueError("Wrong executed case")
    audit = audit_case(
        r.root,
        folder,
        phase,
        r.h,
        i,
        r.item,
        r.forcing_provider,
        previous,
        cb,
        ca,
        r.days,
        months=r.months,
        configuration_path=b.CONFIG,
        frozen=frozen["execution"]["source"]["files"],
        code=frozen["code"],
        completed_states=not r.control
        and (i == 1 or getattr(evaluation, "sample_completed", False)),
        reporting=frozen["qualification"]["reporting"],
        evaluation=evaluation,
    )
    m = r.data["active"]
    v = (r.data["area"] * r.data["H"])[m]
    days = audit["duration_seconds"] / 86400
    end = endpoint(folder / "states.nc")
    names = PROCESSES + ([] if r.control else [SOURCE_NAME])
    with xr.open_dataset(folder / "tendencies.nc") as d:
        if not all(np.isnan(x.values[~m]).all() for x in d.data_vars.values()):
            raise ValueError("Incorrect tendency mask")
        inc = np.stack([d[k].values[m] * days for k in names])
        work, change, error = quadratic_allocation(
            previous[m], end[m], inc, d.numerical_residual.values[m] * days
        )
        audit["quadratic_K2_m3"] = dict(
            change=float(v @ change),
            processes={
                k: float(v @ x)
                for k, x in zip(names + ["numerical_residual"], work, strict=True)
            },
            error=float(v @ error),
        )
        audit["extrema_K_day"] = {
            k: [float(x.values[m].min()), float(x.values[m].max())]
            for k, x in d.data_vars.items()
        }
    budget = read(folder / "budget.json")
    exchange = read(folder / "physical_exchange.json")
    regional = read(folder / "regional.json")["full_active"]
    for k, value in regional["transport_J"].items():
        if value != exchange[k + "_J"]:
            raise ValueError("Transport allocation mismatch")
    if not r.control:
        if (
            exchange["prescribed_subsurface_incoming_J"] != 0
            or budget[SOURCE_NAME + "_J"] != 0
        ):
            raise ValueError("Unexpected incoming source")
        np.testing.assert_allclose(
            exchange["import_J"]
            - exchange["export_J"]
            - exchange["down_A_J"]
            + exchange["split_quadrature_mismatch_J"],
            budget["horizontal_advective_flux_J"]
            + budget["advection_divergence_correction_J"]
            + budget["obduction_damping_J"],
            rtol=1e-10,
            atol=1e5,
        )
    step = r.days * 86400
    if evaluation is not None:
        seconds = audit["duration_seconds"]
        step = seconds / int(np.ceil(seconds / step))
    if getattr(evaluation, "experimental_split", None):
        # The independent monthly audit checked every stage and both clocks.
        expected = [
            (s["physical_offset_seconds"], s["dt_seconds"])
            for s in read(folder / "stages.json")
            if s["operator"] == "A"
        ]
        actual = [
            (s["offset_seconds"], s["coupling_dt_seconds"])
            for s in read(folder / "advection.json")
        ]
        if actual != expected:
            raise ValueError("Wrong advection bracket")
        step /= 2
    else:
        for j, row in enumerate(read(folder / "advection.json")):
            if (
                row["offset_seconds"] != (j // 2) * step + (j % 2) * (step / 2)
                or row["coupling_dt_seconds"] != step / 2
            ):
                raise ValueError("Wrong advection bracket")
    for row in read(folder / "solves.json"):
        if (
            row["implicit_method"],
            row["cg_rtol"],
            row["cg_atol"],
            row["dt_seconds"],
        ) != (
            r.case.method,
            r.case.cg_rtol if evaluation is None else evaluation.rtol,
            0 if evaluation is None else evaluation.atol,
            step,
        ):
            raise ValueError("Changed solver schedule")
    return audit


def masks_for(r):
    # Same native velocity reduction as circulation_selection; no viewer cache.
    path = next(iter(verified_products(r.root, r.h, native_only=True).values()))
    core = r.data["core"]
    with xr.open_dataset(path) as ds:
        mapping = block_layout(ds.latitude, ds.longitude, 2)[0]
        valid = (ds.active.values == 1) & (ds.vector.values == 1)
        speed = np.hypot(
            *[
                aggregate(
                    ds[k].values / ds.H.values,
                    ds.area.values,
                    mapping,
                    core.shape,
                    valid,
                )
                for k in ("M_total_x", "M_total_y")
            ]
        )
    data = dict(r.data, diagnostic_speed_m_s=np.where(core, speed, np.nan))
    return scopes(dict(r.item, data=data), None, r.locations)


def publish(path, record):
    if path.is_symlink():
        raise ValueError("Unsafe verification path")
    if not path.exists():
        atomic_json(path, record)
    if encode(read(path)) != encode(record):
        raise ValueError("Changed verification proof")


def refinement_reports(r, left, right):
    masks = masks_for(r)
    criteria = b.frozen_config(r.root)["numerics"]
    rows = []
    physical = []
    with (
        xr.open_dataset(left / "states.nc") as a,
        xr.open_dataset(right / "states.nc") as z,
    ):
        av, bv = a.temperature_anomaly.values, z.temperature_anomaly.values
        np.testing.assert_array_equal(a.time, z.time[::2])
        np.testing.assert_array_equal(av[0], bv[0])
        for j in range(1, 59):
            t = j * 43200
            rows.extend(
                comparison(
                    av[j : j + 1], bv[2 * j : 2 * j + 1], r.data, masks, [t], criteria
                )
            )
            diff = av[j] - bv[2 * j]
            physical.append(
                dict(
                    time_seconds=t,
                    heat_difference_J={
                        k: float(
                            1025
                            * 3990
                            * np.sum((r.data["area"] * r.data["H"])[m] * diff[m])
                        )
                        for k, m in masks.items()
                        if m.any()
                    },
                )
            )
    failures = [x for x in rows if not x["passed"]]
    if len(rows) != 58 * sum(m.any() for m in masks.values()) or not rows:
        raise ValueError("Incomplete refinement")
    return dict(
        rows=rows,
        failures=failures,
        all_passed=not failures,
        hemisphere=r.h,
        left_sha256=digest(left / "states.nc"),
        right_sha256=digest(right / "states.nc"),
    ), dict(rows=physical)


def refine(history, key, r, previous, cb, ca):
    fine = history.rs["fine", r.h]
    out = history.out
    path = out / "numerical_verification" / key

    def compute(folder):
        fine.month(
            1,
            previous,
            cb,
            ca,
            folder,
            completed_states=True,
            provenance=history.provenance("refinement", r.h),
        )

    def validate(folder):
        return verify(folder, fine, 1, previous, cb, ca, history.identity)

    audit, _ = recover_or_compute(
        history.root, path, REQUIRED, out / "interrupted", compute, validate
    )
    publish(path / "independent_physical_audit.json", audit)
    records = file_records(history.root, path)
    result, physical = refinement_reports(r, out / key, path)
    for suffix, data in [("", result), ("_physical", physical)]:
        target = out / f"half_quarter_L0_{r.h}_2008-02{suffix}.json"
        publish(target, data)
        records[str(target.relative_to(history.root))] = digest(target)
    if not result["all_passed"]:
        raise RuntimeError("February timestep verification failed")
    return records


def verify_membership(history):
    """Reject additional scientific products outside the bounded transaction folders."""
    out = history.out
    expected = {
        out / name
        for name in (
            "inputs.json",
            "initial_north.nc",
            "initial_south.nc",
            "writer.lock",
        )
    }
    for key in history.order:
        marker = history.marker(key)
        expected.update((marker, history.head(key)))
        # A crash after head publication may leave the verified draft hard link.
        draft = history.draft(key)
        if draft.exists() and not draft.is_symlink() and draft.samefile(marker):
            expected.add(draft)
        receipt = read(marker)
        for group in ("files", "verification_files"):
            expected.update(history.root / name for name in receipt[group])
    from ssta_model.accepted_history import pending

    actual = {
        p
        for p in out.rglob("*")
        if (p.is_file() or p.is_symlink())
        and not pending(p)
        and p.name != ".DS_Store"
        and not p.is_relative_to(out / "interrupted")
    }
    if actual != expected:
        raise ValueError("Unexpected E03d/E04f output membership")
