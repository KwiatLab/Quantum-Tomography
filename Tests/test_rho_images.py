"""Regression test: density matrix plots for 3+ qubits."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

import QuantumTomography as qLib


@pytest.mark.parametrize("n_qubits", [1, 2, 3])
def test_rho_images(n_qubits, tmp_path):
    rho = np.eye(2**n_qubits) / 2**n_qubits
    qLib.makeRhoImages(rho, plt)
    plt.close("all")
    qLib.saveRhoImages(rho, str(tmp_path))
    plt.close("all")
