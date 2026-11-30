"""Regression tests for the Quantum-Tomography command line script."""

import re
import sys

import numpy as np
import pytest

import QuantumTomography as qLib
from QuantumTomography import cli


def run_cli(tmp_path, monkeypatch, error_estimation):
    t = qLib.Tomography(2)
    t.conf["Bellstate"] = 1
    measurements = t.getStandardBasis(2, 1)
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    kets = [np.kron(m[:2], m[2:]) for m in measurements]
    counts = np.array([1e4 * abs(np.vdot(ket, bell)) ** 2 + 10 for ket in kets])
    t.StateTomography(measurements, counts)
    t.exportToEval(tmp_path / "eval.txt")
    evaltxt = (tmp_path / "eval.txt").read_text()
    evaltxt = evaltxt.replace("conf['doerrorestimation'] = 0", f"conf['doerrorestimation'] = {error_estimation}")
    (tmp_path / "eval.txt").write_text(evaltxt)

    monkeypatch.setattr(sys, "argv", ["Quantum-Tomography", "-i", str(tmp_path / "eval.txt"), "-s", str(tmp_path)])
    cli.main()
    return (tmp_path / "TomoOutPut" / "outPut.html").read_text()


@pytest.mark.parametrize("error_estimation", [0, 3])
def test_cli_bell_table(tmp_path, monkeypatch, error_estimation):
    html = run_cli(tmp_path, monkeypatch, error_estimation)
    rows = dict(re.findall(r"<tr><td>(s|a|a'|b|b')</td><td>([^<]*)</td>", html))
    errors = re.findall(r"<td>\+/- [^<]*</td>", html)
    assert len(errors) == (5 if error_estimation else 0)
    assert set(rows) == {"s", "a", "a'", "b", "b'"}
    # S of a Bell state is close to 2 * sqrt(2) and has no unit
    assert 2.5 < float(rows["s"]) < 2 * np.sqrt(2) + 1e-6
    # Angles are shown in degrees
    for name in ["a", "a'", "b", "b'"]:
        assert rows[name].endswith("&deg;")
        assert 0 <= float(rows[name].split()[0]) <= 180
