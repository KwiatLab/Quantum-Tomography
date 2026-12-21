"""Regression tests for reading and writing configuration options."""

import copy
import json
from pathlib import Path

import numpy.testing as npt

import QuantumTomography as qLib

BELL = json.loads((Path(__file__).parent.parent / "ExampleFiles" / "bell_state_example.json").read_text())


def run_json(data):
    t = qLib.Tomography()
    t._import_data(copy.deepcopy(data))
    return t.run_tomography()[0]


def test_conf_accepts_n_for_no():
    t = qLib.Tomography()
    t.conf["Bellstate"] = "n"
    assert t.conf["Bellstate"] == 0


def test_1det_json_without_coincidence_window():
    data = copy.deepcopy(BELL)
    del data["coincidence_window"]
    npt.assert_allclose(run_json(data), run_json(BELL), atol=1e-6)


def test_1det_json_with_relative_intensity():
    data = copy.deepcopy(BELL)
    for datum in data["data"]:
        datum["relative_intensity"] = 1.0
    npt.assert_allclose(run_json(data), run_json(BELL), atol=1e-6)

