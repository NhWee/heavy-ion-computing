"""Parton distribution functions for Module 5, from PYTHIA's own PDF grids.

WHY NOT LHAPDF
--------------
LHAPDF is the standard library, but it is not on PyPI and its PDF-set servers
were unreachable from the cloud session.  PYTHIA ships LHAPDF-format grids for
the PDFs its tunes use (NNPDF2.3/3.1, CTEQ6) and the EPS09 LO nuclear
modification for lead -- enough for every question in this module.  The same
code runs on the conda `pythia8` in the WSL2 environment.

CONVENTIONS
-----------
xf(id, x, Q2) returns x times the number density of parton id at momentum
fraction x and scale Q^2 (GeV^2).  PDG codes: 1 d, 2 u, 3 s, 4 c, 5 b, 21 g,
negative = antiquark.  Valence = q - qbar.

NUCLEAR PDFs
------------
EPS09 gives, per nucleon, f_i^A(x, Q2) = R_i^A(x, Q2) f_i^nucleon(x, Q2) with
isospin: f^nucleon = (Z f^p + (A - Z) f^n) / A, f^n from f^p by u <-> d.  The
ratio R_i^A < 1 at small x is SHADOWING, > 1 around x ~ 0.1 ANTISHADOWING,
< 1 at x ~ 0.3-0.7 the EMC effect, and > 1 near x -> 1 Fermi motion.  EPS09
uncertainties are Hessian (15 eigenvector pairs, members 1-30, member 0 is
the central fit) at 90 % confidence level.
"""
from __future__ import annotations

import os
import pathlib

import numpy as np

PB208 = 1000822080
PROTON_SET = "NNPDF23_lo_as_0130_qed_0000.dat"     # the PDF the Monash tune uses


def pythia_module():
    """A PYTHIA Python module that exposes the PDF classes.

    The conda-forge `pythia8` bindings (WSL2 hic env) do NOT expose LHAGrid1 /
    EPS09; the PyPI wheel `pythia8mc` does.  Do NOT pip-install pythia8mc into
    the conda env: it overwrites conda's share/Pythia8 data and conda PYTHIA
    then refuses to start (troubleshooting #22, #24).  Use a venv:
    python -m venv --system-site-packages .venv-pdf && .venv-pdf/bin/pip install pythia8mc
    pythia8mc is tried FIRST, so the conda library is not loaded into the
    same process as the PyPI one only to be rejected.
    """
    why = []
    for name in ("pythia8mc", "pythia8"):
        try:
            mod = __import__(name)
        except ImportError:
            continue
        if not (hasattr(mod, "LHAGrid1") and hasattr(mod, "EPS09")):
            why.append(f"{name}: no LHAGrid1/EPS09")
            continue
        # The class can be present WITHOUT a usable constructor: pythia8mc
        # 8.312.x exports LHAGrid1 but `LHAGrid1(...)` raises "No constructor
        # defined" (troubleshooting #32).  Probe it on a grid that is not there:
        # a usable binding fails later (missing file), an unusable one at once.
        try:
            mod.LHAGrid1(2212, "no-such-grid.dat", "/nonexistent")
        except TypeError as exc:
            if "constructor" in str(exc):
                why.append(f"{name}: LHAGrid1 has no Python constructor in this version")
                continue
        except Exception:                                   # noqa: BLE001 -- any other error means it exists
            pass
        return mod
    raise ImportError("no PYTHIA Python module with usable LHAGrid1/EPS09 (" + "; ".join(why or ["none installed"])
                      + "); use pythia8mc 8.318 (8.312-8.317 lack the constructor) in a venv, e.g. "
                      "python -m venv --system-site-packages .venv-pdf && .venv-pdf/bin/pip install 'pythia8mc==8.318.3'")


def pdfdata_path() -> str:
    """Directory of PYTHIA's PDF grids, found the way PYTHIA finds xmldoc."""
    if os.environ.get("PYTHIA8DATA"):
        cand = pathlib.Path(os.environ["PYTHIA8DATA"]).parent / "pdfdata"
        if cand.exists():
            return str(cand)
    py = pythia_module().Pythia("", False)
    xml = pathlib.Path(py.settings.word("xmlPath"))
    cand = xml.parent / "pdfdata"
    if cand.exists():
        return str(cand)
    raise FileNotFoundError(f"PYTHIA pdfdata not found next to {xml}")


class ProtonPDF:
    def __init__(self, grid: str = PROTON_SET, beam: int = 2212):
        self.p8 = pythia_module()
        self.grid = grid
        self.pdf = self.p8.LHAGrid1(beam, grid, pdfdata_path())

    def xf(self, pid, x, q2):
        x = np.atleast_1d(np.asarray(x, float))
        return np.array([self.pdf.xf(int(pid), float(xi), float(q2)) for xi in x])

    def valence(self, flavour, x, q2):
        return self.xf(flavour, x, q2) - self.xf(-flavour, x, q2)


class NuclearRatio:
    """EPS09 LO for Pb-208: R_i(x, Q2) = f_i^Pb / f_i^(isospin-averaged nucleon)."""
    N_MEMBERS = 31

    def __init__(self, proton: ProtonPDF | None = None):
        self.p8 = pythia_module()
        self.proton = proton or ProtonPDF()
        self.neutron = ProtonPDF(self.proton.grid, beam=2112)
        self._members = {}
        self.A, self.Z = 208, 82

    def _member(self, m):
        if m not in self._members:
            self._members[m] = self.p8.EPS09(PB208, 1, m, pdfdata_path(), self.proton.pdf)
        return self._members[m]

    def nucleon_xf(self, pid, x, q2):
        return (self.Z * self.proton.xf(pid, x, q2) + (self.A - self.Z) * self.neutron.xf(pid, x, q2)) / self.A

    def ratio(self, pid, x, q2, member=0):
        x = np.atleast_1d(np.asarray(x, float))
        e = self._member(member)
        num = np.array([e.xf(int(pid), float(xi), float(q2)) for xi in x])
        return num / self.nucleon_xf(pid, x, q2)

    def ratio_band(self, pid, x, q2):
        """Central value and symmetric Hessian uncertainty (90 % CL)."""
        r0 = self.ratio(pid, x, q2, 0)
        d2 = np.zeros_like(r0)
        for k in range(1, 16):
            d2 += (self.ratio(pid, x, q2, 2 * k - 1) - self.ratio(pid, x, q2, 2 * k)) ** 2
        return r0, 0.5 * np.sqrt(d2)


class EPPS21Ratio:
    """EPPS21 NLO nuclear modification for Pb-208 through LHAPDF.

    EPPS21 (Eskola, Paakkinen, Paukkunen, Salgado, arXiv:2112.12462) is the
    successor of EPS09, at NLO with LHC p-Pb data.  Its LHAPDF grid for a nucleus
    has 107 members: 0 central (with the central CT18ANLO), 1-48 the 24 nuclear
    eigenvector pairs, 49-106 the fits repeated with each of the 58 CT18ANLO
    error sets (EPPS21 web page / paper).  The nuclear modification of the bound
    proton is therefore
        R_k = f_k^{p/Pb} / f^{p, CT18ANLO}_{j(k)},  j = 0 for k <= 48, j = k - 48 above,
    and the two uncertainties (asymmetric Hessian over each set of pairs, at the
    confidence level of the sets, 90 %) are added in quadrature as the paper
    recommends.  Needs the `lhapdf` Python module (conda-forge lhapdf in the
    WSL2 hic env) and the two sets installed, e.g.
        lhapdf install EPPS21nlo_CT18Anlo_Pb208 CT18ANLO
    Check the nuclear set's exact name with `lhapdf list | grep -i epps21`.
    """
    N_NUC, N_BASE = 48, 58

    def __init__(self, nuclear_set: str = "EPPS21nlo_CT18Anlo_Pb208", proton_set: str = "CT18ANLO"):
        import lhapdf                                   # noqa: PLC0415 -- optional dependency
        lhapdf.setVerbosity(0)
        self.names = (nuclear_set, proton_set)
        self.nuc = lhapdf.mkPDFs(nuclear_set)
        self.prot = lhapdf.mkPDFs(proton_set)
        if len(self.nuc) != 1 + self.N_NUC + self.N_BASE or len(self.prot) != 1 + self.N_BASE:
            raise RuntimeError(f"{nuclear_set} has {len(self.nuc)} members and {proton_set} {len(self.prot)}; "
                               f"expected {1 + self.N_NUC + self.N_BASE} and {1 + self.N_BASE} (EPPS21 layout)")

    def ratio_member(self, pid, x, q2, k):
        x = np.atleast_1d(np.asarray(x, float))
        j = 0 if k <= self.N_NUC else k - self.N_NUC
        num = np.array([self.nuc[k].xfxQ2(int(pid), float(xi), float(q2)) for xi in x])
        den = np.array([self.prot[j].xfxQ2(int(pid), float(xi), float(q2)) for xi in x])
        return num / den

    @staticmethod
    def _hessian(r0, members):
        up, dn = np.zeros_like(r0), np.zeros_like(r0)
        for a, b in zip(members[0::2], members[1::2]):
            up += np.maximum.reduce([a - r0, b - r0, np.zeros_like(r0)]) ** 2
            dn += np.maximum.reduce([r0 - a, r0 - b, np.zeros_like(r0)]) ** 2
        return np.sqrt(dn), np.sqrt(up)

    def ratio_band(self, pid, x, q2):
        """(R0, minus, plus): nuclear and baseline Hessian errors in quadrature."""
        r = [self.ratio_member(pid, x, q2, k) for k in range(1 + self.N_NUC + self.N_BASE)]
        r0 = r[0]
        nm, npl = self._hessian(r0, r[1:1 + self.N_NUC])
        bm, bpl = self._hessian(r0, r[1 + self.N_NUC:])
        return r0, np.hypot(nm, bm), np.hypot(npl, bpl)


def integrate_logx(f, x_min=1e-6, x_max=1.0, n=4000):
    """Integral of f(x) dx on a log grid (trapezoid in x)."""
    x = np.geomspace(x_min, x_max * (1 - 1e-9), n)
    return float(np.trapezoid(f(x), x))


__all__ = ["ProtonPDF", "NuclearRatio", "EPPS21Ratio", "pdfdata_path", "integrate_logx", "PROTON_SET", "PB208"]
