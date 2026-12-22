"""Regression tests for importing JSON data with two detectors per qubit."""

import copy
import json
from pathlib import Path

import numpy as np
import numpy.testing as npt
import pytest

import QuantumTomography as qLib
from QuantumTomography.Utilities import cast_to_numpy, get_all_measurements_from_data

TWO_DET = json.loads((Path(__file__).parent.parent / "ExampleFiles" / "2n_detector_example.json").read_text())


def run_json(data):
    t = qLib.Tomography()
    t._import_data(copy.deepcopy(data))
    return t.run_tomography()[0]


def test_relative_intensity_is_applied():
    scaled = copy.deepcopy(TWO_DET)
    for datum in scaled["data"]:
        datum["relative_intensity"] = 3.0 if set(datum["basis"]) <= {"H", "V"} else 1.0
        datum["counts"] = [c * datum["relative_intensity"] for c in datum["counts"]]
    npt.assert_allclose(run_json(scaled), run_json(TWO_DET), atol=1e-4)


def test_data_order_is_irrelevant():
    shuffled = copy.deepcopy(TWO_DET)
    np.random.shuffle(shuffled["data"])
    npt.assert_allclose(run_json(shuffled), run_json(TWO_DET), atol=1e-4)


def test_orthogonal_partner_found_with_rounding_error():
    data = copy.deepcopy(TWO_DET)
    data["measurement_states"]["D"] = [np.cos(0.3), np.sin(0.3)]
    data["measurement_states"]["A"] = [np.sin(0.3), -np.cos(0.3)]
    run_json(data)


def test_measurement_projectors_are_normalised():
    # The example file uses unnormalised states such as D = [1, 1]
    data = copy.deepcopy(TWO_DET)
    for name in data["measurement_states"]:
        cast_to_numpy(data["measurement_states"], name)
    for projector in get_all_measurements_from_data(data):
        npt.assert_allclose(np.linalg.norm(projector.reshape(-1, 2), axis=1), 1)


def test_missing_detectors_used_raises():
    data = copy.deepcopy(TWO_DET)
    for datum in data["data"]:
        del datum["detectors_used"]
    with pytest.raises(ValueError, match="detectors_used"):
        run_json(data)


@pytest.mark.parametrize("swap", [False, True])
def test_duplicate_detector_tuple_within_setting_raises(swap):
    data = copy.deepcopy(TWO_DET)
    records = data["data"]
    indices = {"".join(row["basis"]): i for i, row in enumerate(records)}
    hh, hv = indices["HH"], indices["HV"]
    # With the same detector IDs, sorting preserves input order for these
    # two different outcomes and can put either count in the first column.
    records[hv]["detectors_used"] = records[hh]["detectors_used"].copy()
    if swap:
        records[hh], records[hv] = records[hv], records[hh]
    with pytest.raises(ValueError, match="duplicate detectors_used"):
        qLib.Tomography()._import_data(data)


def test_detector_tuples_can_be_reused_across_settings():
    data = copy.deepcopy(TWO_DET)
    rows = {"".join(row["basis"]): row for row in data["data"]}
    # Give every outcome a distinct count so even a swap of equal bins is visible.
    for count, basis in enumerate(("HH", "HV", "VH", "VV", "HD", "HA", "VD", "VA"), start=1):
        rows[basis]["counts"][-1] = count
    # Interleave two settings that use the same four detector tuples.
    data["data"] = [rows[key] for key in ("HV", "VD", "VV", "HD", "VH", "VA", "HH", "HA")]
    tomo = qLib.Tomography()
    tomo._import_data(data)
    npt.assert_array_equal(sorted(tomo.counts.tolist()), [[1, 2, 3, 4], [5, 6, 7, 8]])
