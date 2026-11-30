"""Regression test: the MLE/HMLE starting intensity must account for drift correction."""

import numpy as np
import numpy.testing as npt
import pytest

import QuantumTomography as qLib
import QuantumTomography.TomoClass as TomoClass


@pytest.mark.parametrize("method", ["MLE", "HMLE"])
def test_starting_intensity_with_drift_correction(method, monkeypatch):
    t = qLib.Tomography(2)
    t.conf["Beta"] = 0.5
    measurements = t.getStandardBasis(2, 1)
    intensities = np.linspace(1, 3, len(measurements))
    counts = np.round(1000 * intensities)  # constant counts per unit intensity, in whole photons

    starting_points = []

    def fake_leastsq(func, x0, **kwargs):
        starting_points.append(x0)
        return [x0]

    monkeypatch.setattr(TomoClass, "leastsq", fake_leastsq)
    t.StateTomography(measurements, counts, intensities=intensities, method=method)
    start = qLib.t_to_density(starting_points[0], normalize=False)
    # mean(counts / intensities) per measurement, times the dimension
    npt.assert_allclose(np.real(np.trace(start)), 1000 * 4, rtol=1e-2)
