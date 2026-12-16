"""Regression tests: normalised counts give the raw-count state, and error estimation on them fails clearly."""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

import QuantumTomography as qLib

BELL = json.loads((Path(__file__).parent.parent / "ExampleFiles" / "bell_state_example.json").read_text())


def bell_counts(seed=0):
    """Poisson-sampled 2-qubit Bell state counts, about 100 per measurement, several of them 0."""
    data = copy.deepcopy(BELL)
    rng = np.random.default_rng(seed)
    for datum in data["data"]:
        datum["counts"] = [int(c) for c in rng.poisson(datum["counts"])]
    return data


def import_json(data):
    t = qLib.Tomography()
    t._import_data(copy.deepcopy(data))
    return t


def fit(counts):
    t = qLib.Tomography(2)
    return t.StateTomography(t.getStandardBasis(2, 1), counts)[0]


def test_json_counts_normalised_to_sum_1_give_the_raw_counts_state():
    data = bell_counts()
    raw = import_json(data)
    raw.run_tomography()

    total = sum(sum(datum["counts"]) for datum in data["data"])
    for datum in data["data"]:
        datum["counts"] = [c / total for c in datum["counts"]]
    normalised = import_json(data)
    normalised.run_tomography()

    np.testing.assert_allclose(normalised.last_rho, raw.last_rho, atol=1e-5)


def test_json_accepts_whole_number_floats():
    data = copy.deepcopy(BELL)
    for datum in data["data"]:
        datum["counts"] = [float(c) for c in datum["counts"]]
    np.testing.assert_array_equal(import_json(data).counts, import_json(BELL).counts)


def test_fitted_state_does_not_depend_on_the_normalisation():
    counts = np.array([datum["counts"][2] for datum in bell_counts(1)["data"]], dtype=float)
    raw = fit(counts)
    for scale in [1 / counts.sum(), 1e-3 / np.pi, 1e-7, 1e3]:
        np.testing.assert_allclose(fit(counts * scale), raw, atol=1e-5)


def test_error_estimation_on_counts_summing_to_1_raises_a_clear_error():
    counts = np.array([datum["counts"][2] for datum in bell_counts(2)["data"]], dtype=float)
    t = qLib.Tomography(2)
    t.StateTomography(t.getStandardBasis(2, 1), counts / counts.sum(), error=10)
    with pytest.raises(ValueError, match="resamples the counts as photon counts"):
        t.getProperties()
    # The tomography's own data is restored, not left as a resampled copy
    np.testing.assert_array_equal(t.getCoincidences(), counts / counts.sum())


def test_counts_that_are_not_whole_numbers_still_work_with_every_option():
    counts = np.array([50.5, 49.5, 25.2, 74.8, 50.1, 49.9])
    t = qLib.Tomography(1)
    t.conf["Beta"] = 0.1
    t.StateTomography(t.getStandardBasis(1, 1), counts, method="HMLE", error=3)
    errors = {name: err for name, _, err in t.getProperties()}
    assert errors["purity"] != "NA"
    bell = np.array([datum["counts"][2] for datum in bell_counts(3)["data"]]) * 1.5
    t = qLib.Tomography(2)
    t.conf["DoAccidentalCorrection"] = 1
    singles = np.full((len(bell), 2), 1e3 + 0.5)
    t.StateTomography(t.getStandardBasis(2, 1), bell, singles=singles, time=np.ones(len(bell)), window=np.ones(1))
    assert np.all(np.isfinite(t.last_rho))
