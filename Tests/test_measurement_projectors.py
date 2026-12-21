"""Regression tests: measurement projectors must be |psi><psi|, not its complex conjugate."""

import numpy as np
import numpy.testing as npt
import pytest

import QuantumTomography as qLib


def noiseless_counts(rho, measurements):
    """Counts for a 1 detector per qubit measurement of rho."""
    n = measurements.shape[1] // 2
    kets = [np.array(1)] * len(measurements)
    for k in range(n):
        kets = [np.kron(ket, row[2 * k : 2 * k + 2]) for ket, row in zip(kets, measurements)]
    return np.array([1e4 * np.real(ket.conj() @ rho @ ket) for ket in kets])


@pytest.mark.parametrize("n_qubits", [1, 2])
def test_linear_returns_state_not_transpose(n_qubits):
    t = qLib.Tomography(n_qubits)
    rho = qLib.random_density_state(n_qubits)
    measurements = t.getStandardBasis(n_qubits, 1)
    rho_linear = t.StateTomography(measurements, noiseless_counts(rho, measurements), method="LINEAR")[0]
    npt.assert_allclose(rho_linear, rho, atol=1e-6)


@pytest.mark.parametrize("method", ["LINEAR", "MLE"])
def test_global_phase_of_measurement_kets_is_irrelevant(method):
    t = qLib.Tomography(2)
    rho = qLib.random_density_state(2)
    measurements = t.getStandardBasis(2, 1)
    counts = noiseless_counts(rho, measurements)
    phases = np.exp(2j * np.pi * np.random.rand(len(measurements), 2))
    rho_phased = t.StateTomography(measurements * np.repeat(phases, 2, axis=1), counts, method=method)[0]
    assert qLib.fidelity(rho_phased, rho) > 0.999
