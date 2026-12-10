"""Regression tests for buildTomoInput validation."""

import numpy as np
import pytest

import QuantumTomography as qLib


@pytest.mark.parametrize("n_qubits", [1, 2, 3])
def test_2det_counts_are_recognised(n_qubits):
    t = qLib.Tomography(n_qubits)
    measurements = t.getStandardBasis(n_qubits, 2)
    t.buildTomoInput(measurements, np.ones((len(measurements), 2**n_qubits)), -1, 0, -1, -1, 0, 0)
    assert t.conf["NDetectors"] == 2


def test_counts_with_wrong_number_of_columns_raise():
    t = qLib.Tomography(3)
    measurements = t.getStandardBasis(3, 2)
    with pytest.raises(ValueError, match="2\\*\\*NQubits"):
        t.buildTomoInput(measurements, np.ones((len(measurements), 6)), -1, 0, -1, -1, 0, 0)


def test_wrong_length_time_raises():
    t = qLib.Tomography(1)
    with pytest.raises(ValueError, match="Invalid time array"):
        t.StateTomography(t.getStandardBasis(1, 1), np.ones(6), time=np.ones(3))
