"""Free streaming + Landau matching: conservation, symmetry, limits."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from hicpy.freestream import landau_match, stream  # noqa: E402


def _gauss(x, sx=2.0, sy=2.0, x0=0.0):
    X, Y = np.meshgrid(x, x, indexing="ij")
    return np.exp(-(X - x0) ** 2 / (2 * sx ** 2) - Y ** 2 / (2 * sy ** 2))


def test_energy_per_rapidity_conserved():
    x = np.linspace(-15, 15, 151); dx = x[1] - x[0]
    F = _gauss(x)
    for tau in (0.5, 1.0, 2.0):
        T = stream(F, x, tau)
        assert abs(tau * T["T00"].sum() / F.sum() - 1) < 1e-3


def test_isotropic_gaussian_flows_radially_and_is_traceless():
    x = np.linspace(-15, 15, 151)
    T = stream(_gauss(x), x, 1.0)
    fl = landau_match(T)
    i0 = 75
    assert abs(fl["ux"][i0, i0]) < 1e-6 and abs(fl["uy"][i0, i0]) < 1e-6
    assert fl["ux"][i0 + 15, i0] > 0.05 and fl["ux"][i0 - 15, i0] < -0.05        # outward
    assert abs(fl["uy"][i0, i0 + 15] - fl["ux"][i0 + 15, i0]) < 1e-6             # isotropic
    # massless transverse gas: T^00 = T^xx + T^yy (zero longitudinal pressure)
    assert np.allclose(T["T00"], T["Txx"] + T["Tyy"], rtol=1e-9, atol=1e-12)
    # at the centre (u = 0) the shear stress is pi^xx = pi^yy = T^00/2 - e/3 = e/6 > 0
    e = fl["e"][i0, i0]
    assert abs(fl["pixx"][i0, i0] - e / 6) < 1e-6 * e and abs(fl["pixy"][i0, i0]) < 1e-9


def test_landau_match_of_a_boosted_perfect_fluid():
    e0, v = 2.0, 0.4
    g = 1 / np.sqrt(1 - v * v); P = e0 / 3
    u = np.array([g, g * v, 0.0])
    Tm = (e0 + P) * np.outer(u, u) - P * np.diag([1.0, -1.0, -1.0])
    T = {"T00": np.array([Tm[0, 0]]), "T0x": np.array([Tm[0, 1]]), "T0y": np.array([0.0]),
         "Txx": np.array([Tm[1, 1]]), "Txy": np.array([0.0]), "Tyy": np.array([Tm[2, 2]])}
    fl = landau_match(T)
    assert abs(fl["e"][0] - e0) < 1e-9 and abs(fl["ux"][0] - g * v) < 1e-9
    assert max(abs(fl["pixx"][0]), abs(fl["pixy"][0]), abs(fl["piyy"][0])) < 1e-9
