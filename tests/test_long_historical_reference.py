import numpy as np

from ssta_model.long_historical_reference import (
    MONTHS,
    endpoint_path,
    order,
    retain_json,
)


def test_calendar_and_control_model_dependencies(tmp_path):
    assert (
        len(MONTHS) == 480
        and MONTHS[1] == np.datetime64("1979-02")
        and MONTHS[-1] == np.datetime64("2018-12")
    )
    assert len(order()) == 1916
    assert order()[:4] == [
        "L_control/north/1979-02",
        "L0/north/1979-02",
        "L_control/south/1979-02",
        "L0/south/1979-02",
    ]
    assert str(endpoint_path(tmp_path, "L0", "north", 0)).endswith("initial_north.nc")
    assert order()[-1] == "L0/south/2018-12"


def test_final_acceptance_recovery_does_not_overwrite(tmp_path):
    path = tmp_path / "acceptance.json"
    value = {"checks": 24, "all_passed": True}
    retain_json(path, value)
    first = path.read_bytes()
    retain_json(path, value)
    assert path.read_bytes() == first
