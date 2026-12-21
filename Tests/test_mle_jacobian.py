import numpy as np
import pytest

import QuantumTomography as qLib
from QuantumTomography.TomoClassHelpers import maxlike_fitness


def tomography_data(n_qubits, rho, counts_per_measurement, seed):
    tomo = qLib.Tomography()
    tomo.conf["NQubits"] = n_qubits
    tomo.conf["DoErrorEstimation"] = 0
    tomo_input = tomo.getTomoInputTemplate()
    rng = np.random.default_rng(seed)
    for row in tomo_input:
        ket = np.array([1])
        for q in range(n_qubits):
            ket = np.kron(ket, row[n_qubits + 2 + 2 * q : n_qubits + 4 + 2 * q])
        row[n_qubits + 1] = rng.poisson(counts_per_measurement * np.real(ket.conj() @ rho @ ket))
    return tomo, tomo_input


def ghz(n_qubits):
    psi = np.zeros(2**n_qubits, dtype=complex)
    psi[0] = 1
    psi[-1] = np.exp(0.7j)
    psi /= np.linalg.norm(psi)
    return np.outer(psi, psi.conj())


def test_jacobian_matches_central_differences():
    from QuantumTomography.TomoClassHelpers import maxlike_jacobian

    rng = np.random.default_rng(0)
    tomo, tomo_input = tomography_data(2, qLib.random_density_state(2), 1000, seed=1)
    tomo.StateTomography_Matrix(tomo_input, method="LINEAR")  # filter_data reads the last input
    coincidences, measurements, _, accidentals, overall_norms = tomo.filter_data(tomo_input)
    coincidences = np.real(coincidences).flatten().astype(float)
    accidentals = accidentals.flatten()
    overall_norms = rng.uniform(0.5, 1.5, len(coincidences))
    args = (coincidences, accidentals, measurements, overall_norms)
    t = rng.normal(0, 10, 16)

    h = 1e-6
    expected = np.array(
        [(maxlike_fitness(t + h * e, *args) - maxlike_fitness(t - h * e, *args)) / (2 * h) for e in np.eye(len(t))]
    ).T
    np.testing.assert_allclose(maxlike_jacobian(t, *args), expected, rtol=1e-5, atol=1e-8)


@pytest.mark.parametrize("seed", [1, 4])
def test_mle_converges_to_a_stationary_point_for_a_pure_three_qubit_state(seed):
    # For f(rho) = sum_j r_j(rho)^2 and rho = T T^dagger, df/dT = 2 G T with G = df/drho,
    # so the fit is stationary in the T-matrix parameters exactly when G rho = 0.
    tomo, tomo_input = tomography_data(3, ghz(3), 1000, seed)
    # Ask for tight convergence: with an exact Jacobian the fit gets there, with finite differences it stalls.
    tomo.conf["ftol"] = 1e-12
    tomo.conf["xtol"] = 1e-12
    rho, intensity, _ = tomo.StateTomography_Matrix(tomo_input)
    coincidences, measurements, _, accidentals, overall_norms = tomo.filter_data(tomo_input)
    coincidences = np.real(coincidences).flatten()
    accidentals = accidentals.flatten()

    rho_unnormalised = intensity * rho
    p = overall_norms * np.real(np.einsum("kij,ji->k", measurements, rho_unnormalised)) + accidentals
    clipped = p < 0.01  # maxlike_fitness raises these predictions to 0.01, so they have no gradient
    p = np.maximum(p, 0.01)
    r = (p - coincidences) / np.sqrt(p)
    dr_dp = np.where(clipped, 0.0, (p + coincidences) / (2 * p**1.5))
    G = np.einsum("k,kij->ij", 2 * r * dr_dp * overall_norms, measurements)

    # The clipping makes the objective non-smooth at p = 0.01; these seeds stay clear of it.
    assert not clipped.any()
    # Below 1e-3 with the analytic Jacobian, 0.5-3.8 with leastsq's finite differences
    assert np.linalg.norm(G @ rho_unnormalised) < 0.01
