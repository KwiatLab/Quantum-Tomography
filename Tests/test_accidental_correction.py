"""Regression tests for accidental-coincidence correction."""

import numpy as np
import numpy.testing as npt

import QuantumTomography as qLib


def noiseless_counts(rho, measurements):
    """Expected counts, rounded to whole photons, for a 1 detector per qubit measurement of rho."""
    n = measurements.shape[1] // 2
    kets = [np.array(1)] * len(measurements)
    for k in range(n):
        kets = [np.kron(ket, row[2 * k : 2 * k + 2]) for ket, row in zip(kets, measurements)]
    return np.round([1e4 * np.real(ket.conj() @ rho @ ket) for ket in kets])


def test_accidental_correction_3_qubits():
    t = qLib.Tomography(3)
    t.conf["DoAccidentalCorrection"] = 1
    measurements = t.getStandardBasis(3, 1)
    n = len(measurements)
    t.intensities = np.ones(n)
    t.last_input = t.buildTomoInput(
        measurements, np.ones(n), -1, 0, np.ones(n), np.full((n, 3), 1e3), np.array([1.0]), 0
    )
    accidentals = t.filter_data(t.last_input)[3]
    npt.assert_allclose(accidentals, 1e3**3 * 1e-9**2)


def test_linear_subtracts_accidentals():
    t = qLib.Tomography(2)
    t.conf["DoAccidentalCorrection"] = 1
    rho = qLib.random_density_state(2)
    measurements = t.getStandardBasis(2, 1)
    n = len(measurements)
    counts = noiseless_counts(rho, measurements)
    singles = np.full((n, 2), 1e5)
    accidentals = 1e5**2 * 100e-9  # singles product * window [ns] * 1e-9 / time [s]

    def linear(counts, **kwargs):
        return t.StateTomography(measurements, counts, method="LINEAR", **kwargs)[0]

    rho_corrected = linear(counts + accidentals, time=np.ones(n), singles=singles, window=np.array([100.0]))
    t.conf["DoAccidentalCorrection"] = 0
    npt.assert_allclose(rho_corrected, linear(counts), atol=1e-6)


def test_export_keeps_accidental_correction(tmp_path):
    t = qLib.Tomography()
    t.conf["DoAccidentalCorrection"] = 1
    t.exportToConf(tmp_path / "conf.txt")
    imported = qLib.Tomography()
    imported.importConf(tmp_path / "conf.txt")
    assert imported.conf["DoAccidentalCorrection"] == 1


def test_old_format_window_list(tmp_path):
    conf = tmp_path / "conf.txt"
    conf.write_text("conf['NQubits'] = 2\nconf['Window'] = [1, 2, 3, 4]\n")
    t = qLib.Tomography()
    t.importConf(conf)
    npt.assert_array_equal(t.conf["Window"], [1, 2, 3, 4])
