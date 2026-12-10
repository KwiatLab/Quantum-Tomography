"""Regression tests for state property functions."""

import numpy as np
import numpy.testing as npt
import pytest

import QuantumTomography as qLib


def test_negativity_of_separable_states_is_zero():
    assert qLib.negativity(np.eye(4) / 4) == 0
    assert qLib.negativity(qLib.toDensity(np.array([1, 0, 0, 0], dtype=complex))) == 0


def test_purity_of_ket():
    npt.assert_allclose(qLib.purity(np.array([1, 1j]) / np.sqrt(2)), 1)
    npt.assert_allclose(qLib.linear_entropy(np.array([1, 1j]) / np.sqrt(2)), 0, atol=1e-12)


@pytest.mark.parametrize("n", [0, 1, 2])
def test_partial_transpose_of_each_subsystem(n):
    parts = [qLib.random_density_state(1) for _ in range(3)]
    expected = [part.T if k == n else part for k, part in enumerate(parts)]
    kron3 = lambda a, b, c: np.kron(np.kron(a, b), c)
    npt.assert_allclose(qLib.partial_transpose(kron3(*parts), n), kron3(*expected))


def test_remove_global_phase_normalises():
    npt.assert_allclose(qLib.removeGlobalPhase(np.array([2j, 0])), [1, 0], atol=1e-12)
