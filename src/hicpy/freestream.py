"""Pre-equilibrium free streaming and Landau matching (2+1D, boost invariant).

Before hydrodynamics applies, the deposited energy is taken to move as free
massless particles in the transverse plane from tau = 0+ (Broniowski et al.,
PRC 80 034902 (2009), arXiv:0812.3393; Liu, Shen, Heinz, PRC 91 064906 (2015),
arXiv:1504.02160).  If F(x) = dE/(deta_s d^2x) is the initial transverse
energy profile, at proper time tau

    T^{mu nu}(tau, x) = (1/tau) * int dphi/2pi  F(x - tau n(phi)) p^mu p^nu,
    p = (1, cos phi, sin phi, 0),  n = (cos phi, sin phi).

Energy per unit rapidity, tau * int T^{00} d^2x, is conserved, and the
streaming builds up transverse flow and a large shear stress (no longitudinal
pressure).  At tau_fs the tensor is matched to a fluid (Landau frame):
T^mu_nu u^nu = e u^mu, conformal P = e/3, and

    pi^{mu nu} = T^{mu nu} - (e + P) u^mu u^nu + P g^{mu nu},

which is traceless and transverse by construction.  Bulk pressure
Pi = e/3 - P_EOS(e) would be the remaining piece (MUSIC Initial_profile 9).
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import map_coordinates

HBARC = 0.1973269804  # GeV fm


def stream(F, x, tau, n_phi=96):
    """T^{mu nu} components (t, x, y) at tau from F[ix, iy] on the square grid x.
    Returns a dict of arrays T00, T0x, T0y, Txx, Txy, Tyy (units of F / fm)."""
    dx = x[1] - x[0]
    ix, iy = np.meshgrid(np.arange(len(x)), np.arange(len(x)), indexing="ij")
    out = {k: np.zeros_like(F, dtype=float) for k in ("T00", "T0x", "T0y", "Txx", "Txy", "Tyy")}
    for phi in (np.arange(n_phi) + 0.5) * 2 * np.pi / n_phi:
        c, s = np.cos(phi), np.sin(phi)
        Fs = map_coordinates(F, [ix - tau * c / dx, iy - tau * s / dx], order=1, mode="constant", cval=0.0)
        out["T00"] += Fs; out["T0x"] += Fs * c; out["T0y"] += Fs * s
        out["Txx"] += Fs * c * c; out["Txy"] += Fs * c * s; out["Tyy"] += Fs * s * s
    for k in out:
        out[k] /= n_phi * tau
    return out


def landau_match(T, e_floor=1e-12):
    """Landau-frame e, (ux, uy) and pi^{xx}, pi^{xy}, pi^{yy} (P = e/3)."""
    shape = T["T00"].shape
    Tm = np.zeros(shape + (3, 3))
    Tm[..., 0, 0] = T["T00"]; Tm[..., 0, 1] = Tm[..., 1, 0] = T["T0x"]; Tm[..., 0, 2] = Tm[..., 2, 0] = T["T0y"]
    Tm[..., 1, 1] = T["Txx"]; Tm[..., 1, 2] = Tm[..., 2, 1] = T["Txy"]; Tm[..., 2, 2] = T["Tyy"]
    g = np.diag([1.0, -1.0, -1.0])
    M = Tm @ g                                                    # T^mu_nu
    w, v = np.linalg.eig(M)
    w, v = np.real(w), np.real(v)
    # timelike eigenvector: v0^2 - vx^2 - vy^2 > 0; take the largest such eigenvalue
    norm2 = v[..., 0, :] ** 2 - v[..., 1, :] ** 2 - v[..., 2, :] ** 2
    score = np.where(norm2 > 0, w, -np.inf)
    k = np.argmax(score, axis=-1)
    e = np.take_along_axis(w, k[..., None], axis=-1)[..., 0]
    u = np.take_along_axis(v, k[..., None, None], axis=-1)[..., 0]
    nrm = np.sqrt(np.clip(u[..., 0] ** 2 - u[..., 1] ** 2 - u[..., 2] ** 2, 1e-300, None))
    u = u / (np.sign(u[..., 0])[..., None] * nrm[..., None])
    empty = (T["T00"] <= e_floor) | ~np.isfinite(e)
    e = np.where(empty, 0.0, np.clip(e, 0.0, None))
    ux = np.where(empty, 0.0, u[..., 1]); uy = np.where(empty, 0.0, u[..., 2])
    P = e / 3.0
    pixx = T["Txx"] - (e + P) * ux * ux - P
    pixy = T["Txy"] - (e + P) * ux * uy
    piyy = T["Tyy"] - (e + P) * uy * uy - P
    for a in (pixx, pixy, piyy):
        a[empty] = 0.0
    return {"e": e, "ux": ux, "uy": uy, "pixx": pixx, "pixy": pixy, "piyy": piyy}


def write_music_profile(path, x, fluid):
    """MUSIC Initial_profile 9/91/93 text file: header, then per cell
    eta x y e utau ux uy ueta pi^tt pi^tx pi^ty pi^teta pi^xx pi^xy pi^xeta
    pi^yy pi^yeta pi^etaeta.  e in GeV/fm^3; pi in fm^-4 (MUSIC multiplies both
    by s_factor; it rebuilds the tau and eta components from transversality
    and tracelessness)."""
    n = len(x)
    X, Y = np.meshgrid(x, x, indexing="ij")
    cols = np.zeros((n * n, 18))
    cols[:, 1], cols[:, 2] = X.ravel(), Y.ravel()
    ux, uy = fluid["ux"].ravel(), fluid["uy"].ravel()
    cols[:, 3] = fluid["e"].ravel()
    cols[:, 4] = np.sqrt(1 + ux ** 2 + uy ** 2); cols[:, 5] = ux; cols[:, 6] = uy
    cols[:, 12] = fluid["pixx"].ravel() / HBARC
    cols[:, 13] = fluid["pixy"].ravel() / HBARC
    cols[:, 15] = fluid["piyy"].ravel() / HBARC
    with open(path, "w") as f:
        f.write(f"# dummy 1 etamax= 1 xmax= {n} ymax= {n} deta= 0 dx= {x[1]-x[0]:.6g} dy= {x[1]-x[0]:.6g}\n")
        np.savetxt(f, cols, fmt="%.6g")
