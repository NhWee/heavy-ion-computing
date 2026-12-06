#!/usr/bin/env python
"""Modules 9 x 10: parton energy loss in the expanding MUSIC medium.

QUESTION
--------
Module 9 lets partons lose energy in a STATIC medium: the density of wounded
nucleons, frozen at its initial shape.  The real medium expands, cools and
stops being a QGP after ~10 fm/c.  If the same loss is driven by the
temperature of the Module 10 hydro evolution instead, how do the centrality
dependence of R_AA and the high-pT v2 change -- and which one does the CMS
data (HEPData ins1496050, ins1511868) prefer?

MODEL
-----
- Medium: MUSIC (Module 10, eta/s = 0.12 unless --variant) for the SAME
  Glauber events the hydro module uses, with the evolution written out
  (T(tau, x, y) at eta_s = 0 every 0.1 fm/c on a 0.4 fm grid, cells above
  e = 0.18 GeV/fm^3, i.e. the QGP/hadron gas down to the freeze-out).
- Partons: the Module 9 PYTHIA pp sample, each event placed at one binary-
  collision point of the event, moving at the speed of light in the
  transverse plane (mid-rapidity: t = tau).
- Loss:  Delta E = kappa * I_zeta * (E / 10 GeV)^beta,
      hydro:   I_zeta = int_{tau_0}^{T < T_fo} (T / 0.3 GeV)^3 tau^zeta dtau
      static:  I_zeta = int_0^inf rho_wounded(x0 + t n) t^zeta dt   (Module 9)
  rho ~ T^3 for a conformal plasma, so zeta = 0 / 1 are the same "L" and "L^2"
  pictures in the two media.  No loss before tau_0 = 0.6 fm/c (the hydro
  start) -- an assumption, stated.  Both media are evaluated for every parton
  at the same production point and direction, so the difference is the
  expansion alone.
- kappa of each (medium, model) is fixed by the same single point as in
  Module 9: R_AA(0-5 %, 6-9 GeV/c) = 0.133 (CMS).  Everything else is predicted.

USAGE
-----
  python analysis/m10_quench.py media --per-class 6 --jobs 4      # MUSIC with evolution output -> data/generated/m10_quench/
  python analysis/m10_quench.py model                             # needs data/generated/m09_pp.npz (m09_quenching.py pp)
Outputs: results/tables/m10/m10_quench_{hydro,static}.json (the m09_model.json
format, read by analysis/pbpb_data_comparison.py), results/figures/m10/m10_quench.png
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "analysis"))
import m10_hydro as H                                                   # noqa: E402
import m09_quenching as Q                                               # noqa: E402
from hicpy.glauber import PB208, event_geometry, path_integrals, sample_nucleus  # noqa: E402,F401

GEN = ROOT / "data/generated/m10_quench"
TAB, FIG = ROOT / "results/tables/m10", ROOT / "results/figures/m10"
T_REF = 0.3            # GeV
E_CUT = 0.18           # GeV/fm^3, = the freeze-out energy density of Module 10
EVERY_T, EVERY_X = 5, 2


# ===========================================================================
# media: MUSIC with the temperature field written out
# ===========================================================================
def collisions(i):
    """Binary-collision points of Module 10 event i (same nucleons as its IC)."""
    rng = np.random.default_rng([H.SEED0, i])
    b = H.B_MAX * np.sqrt(rng.random())
    pa, pb = H.sample_nucleus(rng, H.PB208), H.sample_nucleus(rng, H.PB208)
    coll, wounded = event_geometry(pa, pb, b, H.SIGMA_NN)
    return coll, wounded


def read_evolution(path):
    """MUSIC output_evolution_data = 2: 16-float header, then nVar floats per
    cell (itau ix iy ieta e P T cs2 ux uy ueta ...), cells below the energy cut
    omitted.  Returns T[itau, ix, iy] in GeV (0 where absent) and the grid."""
    raw = np.fromfile(path, dtype="<f4")
    hd = raw[:16]
    tau0, dtau, nx, dx, xmin, ny, dy, ymin = (float(v) for v in hd[:8])
    nvar = int(hd[15])
    rec = raw[16:].reshape(-1, nvar)
    it, ix, iy = (rec[:, k].astype(int) for k in (0, 1, 2))
    T = np.zeros((it.max() + 1, int(nx) + 1, int(ny) + 1), np.float32)
    T[it, ix, iy] = rec[:, 6]
    return {"T": T, "tau0": tau0, "dtau": dtau, "dx": dx, "xmin": xmin, "dy": dy, "ymin": ymin}


def run_medium(job):
    var, i, s_factor, threads = job
    out = GEN / var / f"ev{i}.npz"
    if out.exists():
        return str(out)
    ev = H.glauber_event(i)
    x = H.grid()
    s = H.entropy_profile(ev, x)
    e2, psi2 = H.eccentricity(s, x, 2)
    d = GEN / var / f"work{i}"
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    H.write_initial(d / "initial.dat", s, x)
    txt = H.music_input(var, s_factor).replace("output_evolution_data 0\n", "output_evolution_data 2\n")
    txt = txt.replace("EndOfData\n", f"output_evolution_every_N_timesteps {EVERY_T}\noutput_evolution_every_N_x {EVERY_X}\n"
                                    f"output_evolution_every_N_y {EVERY_X}\noutput_evolution_every_N_eta 1\n"
                                    f"output_evolution_e_cut {E_CUT}\nEndOfData\n")
    (d / "music_input").write_text(txt)
    env = dict(os.environ, HYDROPROGRAMPATH=str(H.MUSIC_DIR), OMP_NUM_THREADS=str(threads))
    t0 = time.time()
    with open(d / "music.log", "w") as log:
        r = subprocess.run([str(H.MUSIC_EXE), "music_input"], cwd=d, env=env, stdout=log, stderr=subprocess.STDOUT)
    f = d / "evolution_all_xyeta.dat"
    if r.returncode != 0 or not f.exists():
        raise RuntimeError(f"MUSIC failed for event {i}: " + "\n".join((d / "music.log").read_text().splitlines()[-10:]))
    evo = read_evolution(f)
    coll, wounded = collisions(i)
    np.savez_compressed(out, T=evo["T"], grid=np.array([evo["tau0"], evo["dtau"], evo["dx"], evo["xmin"], evo["dy"], evo["ymin"]]),
                        coll=coll.astype(np.float32), wounded=wounded.astype(np.float32), psi2=psi2, eps2=e2,
                        b=ev["b"], npart=ev["npart"], t_music=time.time() - t0)
    shutil.rmtree(d, ignore_errors=True)
    return str(out)


def cmd_media(a):
    cen = H.load_centrality()
    sf = H.load_calib()[a.variant]["s_factor"]
    jobs = [(a.variant, i, sf, a.threads) for c in cen["classes"] for i in c["events"][:a.per_class]]
    print(f"[media] {len(jobs)} MUSIC runs with evolution output ({a.variant}, s_factor {sf:.4g})")
    t0 = time.time()
    with Pool(a.jobs) as p:
        for k, _ in enumerate(p.imap_unordered(run_medium, jobs)):
            if (k + 1) % max(1, len(jobs) // 10) == 0:
                print(f"  {k + 1}/{len(jobs)}, {(time.time() - t0) / 60:.1f} min", flush=True)


# ===========================================================================
# path integrals
# ===========================================================================
def hydro_integrals(med, x0, phi, chunk=20000):
    """I_zeta (zeta = 0, 1) through T(tau, x, y) along x0 + tau (cos phi, sin phi)."""
    from scipy.ndimage import map_coordinates
    T = med["T"]; tau0, dtau, dx, xmin, dy, ymin = med["grid"]
    nt = T.shape[0]
    tau = tau0 + dtau * np.arange(nt)
    w = ((T.astype(np.float64) / T_REF) ** 3)
    out = np.zeros((len(x0), 2))
    for s in range(0, len(x0), chunk):
        xs, ph = x0[s:s + chunk], phi[s:s + chunk]
        px = (xs[:, 0:1] + tau[None, :] * np.cos(ph)[:, None] - xmin) / dx
        py = (xs[:, 1:2] + tau[None, :] * np.sin(ph)[:, None] - ymin) / dy
        pt = np.broadcast_to(np.arange(nt)[None, :], px.shape)
        val = map_coordinates(w, [pt.ravel(), px.ravel(), py.ravel()], order=1, mode="constant", cval=0.0).reshape(px.shape)
        out[s:s + chunk, 0] = val.sum(axis=1) * dtau
        out[s:s + chunk, 1] = (val * tau[None, :]).sum(axis=1) * dtau
    return out


def hadron_arrays(pp, media, rng, n_use):
    """Q.path_lengths with the event pool replaced by the hydro events: one
    pass assigns each pp event an event and a collision point, and both media
    are integrated along the same rays.  Returns (H_hydro, H_static)."""
    ev, par, had = pp["events"], pp["partons"], pp["hadrons"]
    chosen = np.zeros(len(ev), bool)
    for k in (0, 1):
        pool = np.nonzero(ev[:, 1] == k)[0]
        chosen[rng.choice(pool, size=min(n_use, len(pool)), replace=False)] = True
    hsel = chosen[had[:, 0].astype(int)] & Q.domain_mask(ev, had) & (had[:, 1] >= Q.PT_EDGES[0])
    h = had[hsel]
    e_of = h[:, 0].astype(int)
    events = np.unique(e_of)
    m_of_ev = dict(zip(events, rng.integers(0, len(media), size=len(events))))
    pj = h[:, 4].astype(int); has_p = pj >= 0
    plist = np.unique(pj[has_p]); p_ev = par[plist, 0].astype(int)
    order = np.lexsort((-par[:, 1], par[:, 0]))
    first = np.r_[True, par[order[1:], 0] != par[order[:-1], 0]]
    lead_phi = {int(par[r, 0]): par[r, 3] for r in order[first]}
    Ih, Is = np.zeros((len(plist), 2, 3)), np.zeros((len(plist), 2, 3))
    m_of_p = np.array([m_of_ev[e] for e in p_ev])
    for m in np.unique(m_of_p):
        sel = np.nonzero(m_of_p == m)[0]
        med = media[m]
        coll = med["coll"].astype(float)
        x0_ev = {e: coll[rng.integers(0, len(coll))] for e in np.unique(p_ev[sel])}
        x0 = np.array([x0_ev[e] for e in p_ev[sel]])
        phi = par[plist[sel], 3]
        lead = np.array([lead_phi[e] for e in p_ev[sel]]); psi = float(med["psi2"])
        for o, rot in ((0, 0.0), (1, psi - lead), (2, psi + np.pi / 2 - lead)):
            Ih[sel, :, o] = hydro_integrals(med, x0, phi + rot)
            for z in (0, 1):
                Is[sel, z, o] = path_integrals(x0, phi + rot, med["wounded"].astype(float), Q.WIDTH, z)
    where = np.searchsorted(plist, np.where(has_p, pj, plist[0] if len(plist) else 0))
    e_parton = np.where(has_p, par[np.where(has_p, pj, 0), 1], np.inf)
    xp = rng.exponential(1.0, size=max(len(plist), 1))
    X = np.where(has_p, xp[where] if len(plist) else 1.0, 1.0)
    base = {"w": ev[e_of, 0], "pt": h[:, 1], "phi": h[:, 3],
            "psi": np.array([float(media[m_of_ev[e]]["psi2"]) for e in e_of]),
            "e_parton": np.maximum(e_parton, h[:, 1]), "X": X}
    out = []
    for Ip in (Ih, Is):
        Hm = dict(base)
        Hm["I"] = np.where(has_p[:, None, None], Ip[where] if len(plist) else 0.0, 0.0)
        out.append(Hm)
    return out


def cmd_model(a):
    import matplotlib
    matplotlib.use("Agg")
    from hicpy.style import apply_style, save_figure, OKABE_ITO, plt
    pp = dict(np.load(ROOT / "data/generated/m09_pp.npz"))
    cen = H.load_centrality()
    classes = [c["class"] for c in cen["classes"]]
    rng = np.random.default_rng(31)
    Hs = {"hydro": [], "static": []}
    meta = []
    for c in cen["classes"]:
        files = sorted((GEN / a.variant).glob("ev*.npz"))
        ids = set(c["events"])
        media = [dict(np.load(f)) for f in files if int(f.stem[2:]) in ids]
        if not media:
            sys.exit(f"no media for {c['class']}: run `media` first")
        hh, hs = hadron_arrays(pp, media, rng, a.n_use)
        Hs["hydro"].append(hh); Hs["static"].append(hs)
        tl = [m["T"].shape[0] * float(m["grid"][1]) + float(m["grid"][0]) for m in media]
        meta.append({"class": c["class"], "n_media": len(media), "npart": float(np.mean([m["npart"] for m in media])),
                     "eps2": float(np.mean([m["eps2"] for m in media])), "lifetime_fm": float(np.mean(tl))})
        print(f"[{c['class']}] {len(media)} hydro media, QGP+HRG lifetime (e > {E_CUT}) {np.mean(tl):.1f} fm/c, "
              f"{len(hh['pt'])} hadrons")
    edges = Q.PT_EDGES
    res_all = {}
    for medium in ("hydro", "static"):
        res = {"medium": medium, "variant": a.variant, "calibration": Q.CALIB, "pt_edges": edges.tolist(),
               "classes": classes, "npart": [m["npart"] for m in meta], "eps2": [m["eps2"] for m in meta],
               "media": meta, "t_ref_GeV": T_REF, "models": {}}
        for name, (zeta, beta, fluct) in Q.MODELS.items():
            kap = Q.calibrate(Hs[medium][0], zeta, beta, Q.CALIB["raa"], Q.CALIB["pt"], fluct)
            m = {"zeta": zeta, "beta": beta, "fluct": fluct, "kappa": kap, "raa": [], "v2": [], "raa_6_9": [], "v2_10_30": []}
            for Hc in Hs[medium]:
                n0, nq, _ = Q.spectra(Hc, kap, zeta, beta, edges, 0, fluct)
                _, n_in, _ = Q.spectra(Hc, kap, zeta, beta, edges, 1, fluct)
                _, n_out, _ = Q.spectra(Hc, kap, zeta, beta, edges, 2, fluct)
                with np.errstate(invalid="ignore", divide="ignore"):
                    m["raa"].append((nq / n0).tolist())
                    m["v2"].append(((n_in - n_out) / (2 * (n_in + n_out))).tolist())
                s = (edges[:-1] >= 6) & (edges[1:] <= 9)
                m["raa_6_9"].append(float(nq[s].sum() / n0[s].sum()))
                s = (edges[:-1] >= 10) & (edges[1:] <= 30)
                m["v2_10_30"].append(float((n_in[s].sum() - n_out[s].sum()) / (2 * (n_in[s].sum() + n_out[s].sum()))))
            res["models"][name] = m
            print(f"[{medium}] {name:<18} kappa {kap:.4g} | R_AA 6-9: " + " ".join(f"{v:.2f}" for v in m["raa_6_9"])
                  + " | v2 10-30: " + " ".join(f"{v:.3f}" for v in m["v2_10_30"]))
        (TAB / f"m10_quench_{medium}.json").write_text(json.dumps(res, indent=1))
        res_all[medium] = res
    # figure: R_AA(6-9) and v2(10-30) vs centrality, the two media side by side
    apply_style()
    xc = [np.mean([float(v) for v in c.rstrip("%").split("-")]) for c in classes]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    cols = dict(zip(Q.BASE, OKABE_ITO[:4]))
    for medium, ls in (("static", "--"), ("hydro", "-")):
        for name in Q.BASE:
            m = res_all[medium]["models"][name]
            lab = f"{name}, {medium}"
            axs[0].plot(xc, m["raa_6_9"], ls, marker="o", ms=3, color=cols[name], label=lab)
            axs[1].plot(xc, m["v2_10_30"], ls, marker="o", ms=3, color=cols[name], label=lab)
    axs[0].set_ylabel(r"$R_{\rm AA}$, $p_{\rm T}$ 6-9 GeV/$c$"); axs[1].set_ylabel(r"$v_2$, $p_{\rm T}$ 10-30 GeV/$c$")
    for ax in axs:
        ax.set_xlabel("centrality (%)")
    axs[0].legend(fontsize=7, ncol=2)
    axs[0].set_title("same kappa point (0-5 %); solid: MUSIC medium, dashed: static Glauber", fontsize=10)
    fig.tight_layout(); save_figure(fig, FIG / "m10_quench"); plt.close(fig)
    print(f"[out] {TAB}/m10_quench_{{hydro,static}}.json, {FIG}/m10_quench.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("media")
    p.add_argument("--variant", default="nominal", choices=list(H.VARIANTS))
    p.add_argument("--per-class", type=int, default=6)
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    p.add_argument("--threads", type=int, default=1)
    p = sub.add_parser("model")
    p.add_argument("--variant", default="nominal", choices=list(H.VARIANTS))
    p.add_argument("--n-use", type=int, default=300000, help="pp events of each sample per class")
    a = ap.parse_args()
    {"media": cmd_media, "model": cmd_model}[a.cmd](a)


if __name__ == "__main__":
    main()
