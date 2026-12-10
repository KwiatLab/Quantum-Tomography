"""Regression tests: normalised counts are fitted independently of their scale, without Poisson error bars."""

import copy
import json
import warnings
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
    with pytest.warns(UserWarning, match="treated as normalised"):
        normalised.run_tomography()

    np.testing.assert_allclose(normalised.last_rho, raw.last_rho, atol=1e-5)


def test_json_accepts_whole_number_floats():
    data = copy.deepcopy(BELL)
    for datum in data["data"]:
        datum["counts"] = [float(c) for c in datum["counts"]]
    np.testing.assert_array_equal(import_json(data).counts, import_json(BELL).counts)


@pytest.mark.filterwarnings("ignore:The counts are not whole numbers")
def test_fitted_state_does_not_depend_on_the_normalisation():
    counts = np.array([datum["counts"][2] for datum in bell_counts(1)["data"]], dtype=float)
    raw = fit(counts)
    for scale in [1 / counts.sum(), 1e-3 / np.pi, 1e-7]:
        np.testing.assert_allclose(fit(counts * scale), raw, atol=1e-5)


@pytest.mark.filterwarnings("ignore:The counts are not whole numbers")
def test_normalised_counts_have_no_monte_carlo_error_bars():
    t = qLib.Tomography(1)
    t.StateTomography(t.getStandardBasis(1, 1), np.array([0.5, 0.5, 0.25, 0.75, 0.5, 0.5]), error=3)
    assert all(err == "NA" for err in t.getProperties()[:, 2])
    with pytest.raises(ValueError, match="raw"):
        t.tomography_states_generator(3)


def test_normalised_counts_reject_hmle_and_accidental_correction():
    counts = np.array([0.5, 0.5, 0.25, 0.75, 0.5, 0.5])
    t = qLib.Tomography(1)
    t.conf["Beta"] = 0.1
    with pytest.raises(ValueError, match="HMLE needs raw photon counts"):
        t.StateTomography(t.getStandardBasis(1, 1), counts, method="HMLE")
    t = qLib.Tomography(1)
    t.conf["DoAccidentalCorrection"] = 1
    with pytest.raises(ValueError, match="Accidental correction needs raw"):
        t.StateTomography(t.getStandardBasis(1, 1), counts, singles=np.ones((6, 1)) * 0.5, time=np.ones(6), window=1)


def test_raw_counts_do_not_warn():
    t = qLib.Tomography(1)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*normalised.*")
        t.StateTomography(t.getStandardBasis(1, 1), np.array([50, 50, 25, 75, 50, 50]), error=3)
    errors = {name: err for name, _, err in t.getProperties()}
    assert errors["purity"] != "NA"
