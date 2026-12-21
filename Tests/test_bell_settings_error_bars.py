"""Regression test for the Monte Carlo error bars of getBellSettings."""

import json
from pathlib import Path

import numpy as np
import numpy.testing as npt

import QuantumTomography as qLib

BELL = json.loads((Path(__file__).parent.parent / "ExampleFiles" / "bell_state_example.json").read_text())


def test_bell_settings_error_bars():
    t = qLib.Tomography()
    t._import_data(BELL)
    t.run_tomography()
    kwargs = dict(partsize_init=3, partsize=3, t=1)
    names, errors, means = t.getBellSettings(bounds=3, **kwargs).T
    # The first Monte Carlo state is the reconstructed state itself; count it once
    expected = np.array(
        [qLib.getBellSettings_helper(state[0], **kwargs)[:, 1] for state in t.mont_carlo_states], dtype=float
    )
    assert len(t.mont_carlo_states) == 4
    assert list(names) == ["s", "a", "a'", "b", "b'"]
    npt.assert_allclose(means.astype(float), expected.mean(axis=0))
    npt.assert_allclose(errors.astype(float), expected.std(axis=0, ddof=1))
