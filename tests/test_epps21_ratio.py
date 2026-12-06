"""EPPS21Ratio bookkeeping with a stand-in lhapdf module (the real sets are
installed only in the WSL2 env): member -> baseline mapping and the
asymmetric-Hessian combination."""
import sys
import types

import numpy as np
import pytest

sys.path.insert(0, "src")


class _PDF:
    def __init__(self, value):
        self.value = value

    def xfxQ2(self, pid, x, q2):
        return self.value


def _fake_lhapdf(nuc_values, prot_values):
    m = types.ModuleType("lhapdf")
    m.setVerbosity = lambda v: None
    m.mkPDFs = lambda name: [_PDF(v) for v in (nuc_values if "EPPS" in name else prot_values)]
    return m


def test_member_mapping_and_hessian(monkeypatch):
    nuc = [0.8] + [0.8] * 106
    nuc[1], nuc[2] = 0.9, 0.75          # first nuclear pair: +0.1 / -0.05
    nuc[49], nuc[50] = 0.8, 0.8         # baseline pair, numerator unchanged ...
    prot = [1.0] * 59
    prot[1], prot[2] = 0.5, 2.0         # ... but its CT18A member differs: R = 1.6 and 0.4
    monkeypatch.setitem(sys.modules, "lhapdf", _fake_lhapdf(nuc, prot))
    from hicpy.pdfs import EPPS21Ratio
    ep = EPPS21Ratio()
    assert ep.ratio_member(21, [1e-3], 10.0, 49)[0] == pytest.approx(0.8 / 0.5)
    assert ep.ratio_member(21, [1e-3], 10.0, 2)[0] == pytest.approx(0.75)        # nuclear member: central proton
    r0, dm, dp = ep.ratio_band(21, [1e-3], 10.0)
    assert r0[0] == pytest.approx(0.8)
    # nuclear: +0.1 / -0.05; baseline: +0.8 / -0.4 -> quadrature
    assert dp[0] == pytest.approx(np.hypot(0.1, 0.8))
    assert dm[0] == pytest.approx(np.hypot(0.05, 0.4))


def test_wrong_layout_is_refused(monkeypatch):
    monkeypatch.setitem(sys.modules, "lhapdf", _fake_lhapdf([1.0] * 31, [1.0] * 59))
    from hicpy.pdfs import EPPS21Ratio
    with pytest.raises(RuntimeError, match="EPPS21 layout"):
        EPPS21Ratio()
