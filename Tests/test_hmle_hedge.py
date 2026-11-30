"""Regression test: the HMLE hedge must not depend on the source intensity."""

import numpy as np
import numpy.testing as npt

import QuantumTomography as qLib


def test_hedge_does_not_depend_on_intensity():
    t_vals = qLib.density2t(qLib.random_density_state(1))
    measurements = np.array([np.eye(2)], dtype=complex)

    def fitness(scale):
        counts = np.array([scale**2], dtype=float)  # equals the prediction, so only the hedge term is left
        return qLib.maxlike_fitness_hedged(scale * t_vals, counts, np.zeros(1), measurements, 0.5, np.ones(1))

    npt.assert_allclose(fitness(1), fitness(100))
