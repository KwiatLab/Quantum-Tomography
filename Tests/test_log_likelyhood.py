import numpy as np
import numpy.testing as npt

import QuantumTomography as qLib


HV = np.array([np.diag([1, 0]), np.diag([0, 1])])


def test_fractional_predictions_with_integer_counts():
    # Signal [2.5, 2.5] becomes [5.5, 3.5] after weighting and background.
    score = qLib.log_likelyhood(
        5, np.eye(2) / 2, np.array([6, 4]), HV, np.array([0.5, 1.0]), np.array([2.0, 1.0])
    )
    npt.assert_allclose(score, 0.25 / 11 + 0.25 / 7)


def test_zero_prediction_with_zero_observations():
    with np.errstate(divide="raise", invalid="raise"):
        score = qLib.log_likelyhood(10, HV[0], np.array([8, 0]), HV, np.zeros(2))
    npt.assert_allclose(score, 4 / 20)


def test_zero_prediction_with_positive_observations():
    with np.errstate(divide="raise", invalid="raise"):
        score = qLib.log_likelyhood(10, HV[0], np.array([9, 1]), HV, np.zeros(2))
    npt.assert_equal(score, np.inf)
