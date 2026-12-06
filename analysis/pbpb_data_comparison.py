#!/usr/bin/env python
"""Pb-Pb 5.02 TeV: Modules 7, 9 and 10 against the measured tables.

Reads only committed model results (results/tables/m07, m09, m10) and the
HEPData tables fetched by scripts/fetch_hepdata_records.py, so it runs in
seconds and never re-generates events.

  A  multiplicity vs centrality      ALICE ins1410589  vs  Angantyr (M7), MUSIC (M10)
  B  v2{2}, v3{2} vs centrality      ALICE ins1419244  vs  MUSIC variants -> eta/s
  C  v2(pT), v3(pT) 0-5 %, 30-40 %   ALICE ins1419244  vs  MUSIC
  D  pi/K/p: K/pi, p/pi, spectra,    ALICE ins1759506  vs  MUSIC, Angantyr
     truncated <pT>
  E  charged-hadron R_AA(pT)         CMS   ins1496050  vs  energy-loss models (M9)
  F  high-pT v2(pT)                  CMS   ins1511868  vs  energy-loss models (M9)

chi2 conventions (stated in the output JSON): data errors are stat (+) sys in
quadrature and treated as uncorrelated between points -- the systematic part
is in reality correlated across pT/centrality, so chi2/ndf here over-weights
shape differences and the absolute values are a guide, not a p-value.  Model
statistical errors are added in quadrature where the model JSON has them.

    python analysis/pbpb_data_comparison.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from hicpy.hepdata import MissingData, provenance, table  # noqa: E402
from hicpy.style import apply_style, save_figure  # noqa: E402

TAB, FIG = ROOT / "results/tables/data", ROOT / "results/figures/data"
M10_ALL = ("nominal", "ideal", "etas020", "bulk", "freestream", "freestream_bulk", "smash")
M10_VARIANTS = tuple(v for v in M10_ALL if (ROOT / f"results/tables/m10/m10_{v}.json").exists())
M10_LABEL = {"nominal": r"MUSIC $\eta/s$ = 0.12", "ideal": r"MUSIC $\eta/s$ = 0", "etas020": r"MUSIC $\eta/s$ = 0.20",
             "bulk": r"MUSIC 0.12 + $\zeta/s(T)$", "freestream": r"MUSIC 0.12, free streaming",
             "smash": r"MUSIC 0.12 + SMASH", "freestream_bulk": r"MUSIC free streaming + $\zeta/s(T)$"}
M10_COLOR = {"ideal": "#0072B2", "nominal": "#D55E00", "etas020": "#009E73", "bulk": "#E69F00",
             "freestream": "#CC79A7", "smash": "#56B4E9", "freestream_bulk": "#000000"}
# energy-loss model results in the m09_model.json format: (label, file, figure stem)
LOSS_SOURCES = [("M9, static Glauber medium", "results/tables/m09/m09_model.json", ""),
                ("M10 events, MUSIC medium", "results/tables/m10/m10_quench_hydro.json", "_hydro_medium"),
                ("M10 events, static Glauber medium", "results/tables/m10/m10_quench_static.json", "_static_m10events")]
ETAS = {"ideal": 0.0, "nominal": 0.12, "etas020": 0.20}
M9_COLOR = {"L, E^0": "#0072B2", "L^2, E^0": "#D55E00", "L, E^1/3": "#009E73", "L^2, E^1/3": "#CC79A7"}


def cls_bounds(c):
    a, b = c.rstrip("%").split("-")
    return float(a), float(b)


def load(p):
    return json.loads((ROOT / p).read_text())


def merge_data(t, col, lo, hi):
    """Average a data column over the table's centrality bins inside [lo, hi]
    (equal-width-weighted).  stat in quadrature, sys linearly (correlated)."""
    sel = (t.xlo >= lo - 1e-6) & (t.xhi <= hi + 1e-6)
    if not sel.any():
        return np.nan, np.nan, np.nan
    w = (t.xhi - t.xlo)[sel]; w = w / w.sum()
    return (float(np.sum(w * col.y[sel])), float(np.sqrt(np.sum((w * col.stat[sel]) ** 2))),
            float(np.sum(w * col.sys[sel])))


def chi2(model, merr, data, derr):
    m, me, d, de = map(np.asarray, (model, merr, data, derr))
    ok = np.isfinite(m) & np.isfinite(d) & (de > 0)
    r = (m[ok] - d[ok]) ** 2 / (de[ok] ** 2 + np.nan_to_num(me[ok]) ** 2)
    return float(r.sum()), int(ok.sum())


# ===========================================================================
def part_A(out, plt):
    t_dn, t_np = table("ins1410589", "Table2.yaml"), table("ins1410589", "Table1.yaml")
    m07 = {c["class"]: c for c in load("results/tables/m07/m07_PbPb.json")["classes"]}
    m10 = {v: {c["class"]: c for c in load(f"results/tables/m10/m10_{v}.json")["classes"]} for v in M10_VARIANTS}
    classes = ["0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-60%", "60-70%", "70-80%"]
    data = {}
    for c in classes:
        lo, hi = cls_bounds(c)
        y, st, sy = merge_data(t_dn, t_dn.columns[0], lo, hi)
        npart = merge_data(t_np, t_np.columns[0], lo, hi)[0]
        data[c] = {"dndeta": y, "err": float(np.hypot(st, sy)), "npart": npart}
    res = {"data": data, "models": {}}
    rows = [("Angantyr (M7)", m07, "#555555")] + [(M10_LABEL[v], m10[v], M10_COLOR[v]) for v in M10_VARIANTS]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axs[0]
    ax.errorbar([data[c]["npart"] for c in classes], [data[c]["dndeta"] / (data[c]["npart"] / 2) for c in classes],
                yerr=[data[c]["err"] / (data[c]["npart"] / 2) for c in classes], fmt="ko", ms=5, label="ALICE", zorder=5)
    for name, mod, col in rows:
        cs = [c for c in classes if c in mod]
        ax.plot([mod[c]["npart"] for c in cs], [mod[c]["dndeta"] / (mod[c]["npart"] / 2) for c in cs], "-",
                marker="s" if "Angantyr" in name else "o", ms=4, color=col, label=name)
        # prediction test: every class except the calibration class 0-5 % (M10 is tuned there)
        test = [c for c in cs if c != "0-5%" or "Angantyr" in name]
        ratio = {c: mod[c]["dndeta"] / data[c]["dndeta"] for c in cs}
        x2, n = chi2([mod[c]["dndeta"] for c in test], [mod[c].get("dndeta_err", 0) for c in test],
                     [data[c]["dndeta"] for c in test], [data[c]["err"] for c in test])
        res["models"][name] = {"ratio_model_over_data": ratio, "chi2": x2, "ndf": n,
                               "classes_in_chi2": test}
        axs[1].plot([np.mean(cls_bounds(c)) for c in cs], [ratio[c] for c in cs], "-o", ms=4, color=col, label=name)
    ax.set_xlabel(r"$\langle N_{\rm part}\rangle$"); ax.set_ylabel(r"$\frac{dN_{\rm ch}/d\eta}{\langle N_{\rm part}\rangle/2}$, $|\eta|<0.5$")
    ax.legend(fontsize=9); ax.set_title("Pb-Pb 5.02 TeV, ALICE arXiv:1512.06104", fontsize=11)
    ax = axs[1]
    xc = np.array([np.mean(cls_bounds(c)) for c in classes])
    rel = np.array([data[c]["err"] / data[c]["dndeta"] for c in classes])
    ax.fill_between(xc, 1 - rel, 1 + rel, color="0.85", label="ALICE uncertainty")
    ax.axhline(1, color="k", lw=0.8)
    ax.set_xlabel("centrality (%)"); ax.set_ylabel(r"model / ALICE, $dN_{\rm ch}/d\eta$")
    ax.set_title("MUSIC tuned at 0-5 %; Angantyr untuned", fontsize=11); ax.legend(fontsize=8)
    fig.tight_layout(); save_figure(fig, FIG / "data_multiplicity"); plt.close(fig)
    out["A_multiplicity"] = res
    print("\nA  dN_ch/deta, model/ALICE per class (chi2/ndf excludes 0-5 % for MUSIC):")
    for name, r in res["models"].items():
        print(f"   {name:<28} " + " ".join(f"{r['ratio_model_over_data'][c]:.2f}" for c in classes if c in r['ratio_model_over_data'])
              + f"   chi2/ndf = {r['chi2']:.1f}/{r['ndf']}")


# ===========================================================================
def part_B(out, plt):
    t2, t3 = table("ins1419244", "Table1.yaml"), table("ins1419244", "Table2.yaml")
    d2, d3 = t2.column("V2{2"), t3.column("V3{2")
    m10 = {v: {c["class"]: c for c in load(f"results/tables/m10/m10_{v}.json")["classes"]} for v in M10_VARIANTS}
    paired = load("results/tables/m10/m10_paired.json")
    classes = [c for c in m10["nominal"]]
    data = {}
    for n, t, d in ((2, t2, d2), (3, t3, d3)):
        data[n] = {}
        for c in classes:
            lo, hi = cls_bounds(c)
            y, st, sy = merge_data(t, d, lo, hi)
            data[n][c] = (y, float(np.hypot(st, sy)))
    res = {"data": {f"v{n}": data[n] for n in (2, 3)}, "chi2": {}, "eta_s_fit": {}}
    # model vs data chi2 per variant
    for v in M10_VARIANTS:
        for n in (2, 3):
            x2, k = chi2([m10[v][c][f"v{n}"] for c in classes], [m10[v][c][f"v{n}_err"] for c in classes],
                         [data[n][c][0] for c in classes], [data[n][c][1] for c in classes])
            res["chi2"][f"{v}_v{n}"] = {"chi2": x2, "ndf": k}
    # eta/s from the shear-only family, using the SAME-EVENT ratios to nominal
    # (paired, per class): v_n(eta/s) = v_n^nominal x ratio(eta/s); quadratic in eta/s.
    pc = {v: {q["class"]: q for q in paired[v]["per_class"]} for v in ("ideal", "etas020")}
    grid = np.linspace(0.0, 0.30, 301)
    for n in (2, 3):
        chis = np.zeros_like(grid)
        for c in classes:
            ys = np.array([pc["ideal"][c][f"v{n}_ratio"], 1.0, pc["etas020"][c][f"v{n}_ratio"]]) * m10["nominal"][c][f"v{n}"]
            coef = np.polyfit([0.0, 0.12, 0.20], ys, 2)
            pred = np.polyval(coef, grid)
            err2 = data[n][c][1] ** 2 + m10["nominal"][c][f"v{n}_err"] ** 2
            chis += (pred - data[n][c][0]) ** 2 / err2
        i = int(np.argmin(chis))
        inside = grid[chis <= chis[i] + 1.0]
        res["eta_s_fit"][f"v{n}"] = {"best": float(grid[i]), "range_dchi2_1": [float(inside.min()), float(inside.max())],
                                     "chi2_min": float(chis[i]), "ndf": len(classes) - 1,
                                     "extrapolated": bool(grid[i] > 0.20)}
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    xc = [np.mean(cls_bounds(c)) for c in classes]
    for ax, n in zip(axs, (2, 3)):
        ax.errorbar(xc, [data[n][c][0] for c in classes], yerr=[data[n][c][1] for c in classes], fmt="ko", ms=5,
                    label=r"ALICE $v_%d\{2,|\Delta\eta|>1\}$" % n, zorder=5)
        for v in M10_VARIANTS:
            ax.errorbar(xc, [m10[v][c][f"v{n}"] for c in classes], yerr=[m10[v][c][f"v{n}_err"] for c in classes],
                        fmt="-o", ms=4, color=M10_COLOR[v],
                        label=f"{M10_LABEL[v]} ($\\chi^2$/ndf {res['chi2'][f'{v}_v{n}']['chi2']:.0f}/{res['chi2'][f'{v}_v{n}']['ndf']})")
        f = res["eta_s_fit"][f"v{n}"]
        ax.set_title(f"$v_{n}$: best shear-only $\\eta/s$ = {f['best']:.2f} [{f['range_dchi2_1'][0]:.2f}, {f['range_dchi2_1'][1]:.2f}]",
                     fontsize=11)
        ax.set_xlabel("centrality (%)"); ax.set_ylabel(f"$v_{n}\\{{2\\}}$ (charged, |η|<0.8)"); ax.legend(fontsize=8)
        ax.set_ylim(0, None)
    fig.tight_layout(); save_figure(fig, FIG / "data_vn_centrality"); plt.close(fig)
    out["B_vn_centrality"] = res
    print("\nB  v_n{2} vs centrality (ALICE 0.2<pT<5, model 0.2<pT<3):")
    for k, r in res["chi2"].items():
        print(f"   {k:<14} chi2/ndf = {r['chi2']:.1f}/{r['ndf']}")
    for k, f in res["eta_s_fit"].items():
        print(f"   eta/s from {k}: {f['best']:.3f}  (dchi2=1: {f['range_dchi2_1'][0]:.3f}-{f['range_dchi2_1'][1]:.3f})"
              f"  chi2_min {f['chi2_min']:.1f}/{f['ndf']}{'  EXTRAPOLATED beyond 0.20' if f['extrapolated'] else ''}")


# ===========================================================================
def m10_vnpt(var, cls, edges, n):
    """v_n(pT) of charged hadrons from the per-event sums, rebinned to `edges`."""
    cen = load("results/tables/m10/m10_centrality.json")
    ids = set(next(c for c in cen["classes"] if c["class"] == cls)["events"])
    ev = [json.loads(l) for l in (ROOT / f"results/tables/m10/m10_events_{var}.jsonl").read_text().splitlines() if l.strip()]
    ev = [e for e in ev if e["i"] in ids]
    pt = np.round(np.arange(0.0, 3.01, 0.1), 3)
    num = np.sum([e[f"poi{n}_ch_num"] for e in ev], axis=0); den = np.sum([e[f"poi{n}_ch_den"] for e in ev], axis=0)
    c2 = sum(e[f"ref{n}_num"] for e in ev) / sum(e[f"ref{n}_den"] for e in ev)
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (pt[:-1] >= a - 1e-9) & (pt[1:] <= b + 1e-9)
        out.append(num[s].sum() / den[s].sum() / np.sqrt(c2) if s.any() and den[s].sum() > 0 else np.nan)
    return np.array(out), len(ev)


def part_C(out, plt):
    res = {}
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, (cls, tf) in zip(axs, (("0-5%", "Table7.yaml"), ("30-40%", "Table8.yaml"))):
        t = table("ins1419244", tf)
        res[cls] = {}
        for n, mk in ((2, "o"), (3, "s")):
            d = t.column(f"V{n}{{2")
            sel = t.xhi <= 3.0 + 1e-9
            ax.errorbar(t.x[sel], d.y[sel], yerr=d.total[sel], fmt="k" + mk, ms=5, mfc="k" if n == 2 else "none",
                        label=f"ALICE $v_{n}$")
            edges = np.r_[t.xlo[sel], t.xhi[sel][-1]]
            for v in [x for x in ("nominal", "etas020", "bulk", "smash", "freestream") if x in M10_VARIANTS]:
                m, nev = m10_vnpt(v, cls, edges, n)
                ax.plot(t.x[sel], m, "-" if n == 2 else ":", color=M10_COLOR[v], marker=mk, ms=3,
                        mfc=M10_COLOR[v] if n == 2 else "none", label=f"{M10_LABEL[v]}" if n == 2 else None)
                res[cls][f"{v}_v{n}"] = {"pt": t.x[sel].tolist(), "model": m.tolist(), "data": d.y[sel].tolist(),
                                         "data_err": d.total[sel].tolist(), "n_hydro_events": nev}
        ax.set_title(f"{cls}: $v_2$ (filled), $v_3$ (open)", fontsize=11)
        ax.set_xlabel(r"$p_{\rm T}$ (GeV/$c$)"); ax.set_ylabel(r"$v_n\{2\}(p_{\rm T})$"); ax.set_ylim(0, None)
        ax.legend(fontsize=8)
    fig.tight_layout(); save_figure(fig, FIG / "data_vn_pt"); plt.close(fig)
    out["C_vn_pt"] = res


# ===========================================================================
def truncated_meanpt(lo_e, hi_e, y, a=0.4, b=3.0):
    s = (lo_e >= a - 1e-9) & (hi_e <= b + 1e-9)
    c = 0.5 * (lo_e + hi_e)[s]; w = (y * (hi_e - lo_e))[s]
    return float(np.sum(c * w) / np.sum(w))


def part_D(out, plt):
    m10 = {v: {c["class"]: c for c in load(f"results/tables/m10/m10_{v}.json")["classes"]} for v in M10_VARIANTS}
    m07 = {c["class"]: c for c in load("results/tables/m07/m07_PbPb.json")["classes"]}
    classes = list(m10["nominal"])
    tK, tp = table("ins1759506", "table_11.yaml"), table("ins1759506", "table_13.yaml")
    res = {"ratios": {}, "meanpt_0.4_3": {}, "spectra_ratio_0-5": {}}
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, (key, t, sp) in zip(axs, (("K/pi", tK, "K"), ("p/pi", tp, "p"))):
        col = t.columns[1]
        lab = {i: l for i, l in enumerate(t.xlabels)}
        dmap = {}
        for i, l in lab.items():
            a, b = (float(x) for x in l.split("-"))
            dmap[f"{a:g}-{b:g}%"] = (col.y[i], col.total[i])
        cs = [c for c in classes if c in dmap]
        xc = [np.mean(cls_bounds(c)) for c in cs]
        ax.errorbar(xc, [dmap[c][0] for c in cs], yerr=[dmap[c][1] for c in cs], fmt="ko", ms=5, label="ALICE", zorder=5)
        res["ratios"][key] = {"data": {c: dmap[c] for c in cs}}
        for v in M10_VARIANTS:
            cv = [c for c in cs if c in m10[v]]
            r = [m10[v][c][f"dndy_{sp}"] / m10[v][c]["dndy_pi"] for c in cv]
            ax.plot([np.mean(cls_bounds(c)) for c in cv], r, "-o", ms=4, color=M10_COLOR[v], label=M10_LABEL[v])
            res["ratios"][key][v] = dict(zip(cv, r))
        ang = [m07[c]["ratios"][key] for c in cs]
        ax.plot(xc, ang, "--s", ms=4, color="#555555", label="Angantyr (M7)")
        res["ratios"][key]["angantyr"] = dict(zip(cs, ang))
        ax.set_xlabel("centrality (%)"); ax.set_ylabel(key.replace("pi", r"$\pi$") + r" (sum of charges), $|y|<0.5$")
        ax.set_ylim(0, None); ax.legend(fontsize=8)
    fig.tight_layout(); save_figure(fig, FIG / "data_identified"); plt.close(fig)
    # truncated <pT> in 0.4-3.0 GeV/c, from the measured and the model spectra
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.4))
    pt_e = np.round(np.arange(0.0, 3.01, 0.1), 3)
    names = {"pi": r"$\pi^\pm$", "K": r"K$^\pm$", "p": r"p, $\bar{p}$"}
    for ax, (sp, tf) in zip(axs, (("pi", "table_1.yaml"), ("K", "table_3.yaml"), ("p", "table_5.yaml"))):
        t = table("ins1759506", tf)
        mv_list = [x for x in ("nominal", "bulk", "smash", "freestream", "freestream_bulk") if x in M10_VARIANTS]
        res["meanpt_0.4_3"][sp] = {"data": {}, **{v: {} for v in mv_list}}
        dvals = []
        for c in classes:
            a, b = cls_bounds(c)
            col = t.column(0, CENTRALITY=f"{a:.1f}-{b:.1f}")
            dvals.append(truncated_meanpt(t.xlo, t.xhi, col.y))
            res["meanpt_0.4_3"][sp]["data"][c] = dvals[-1]
        xc = [np.mean(cls_bounds(c)) for c in classes]
        ax.plot(xc, dvals, "ko", ms=6, label="ALICE")
        for v in mv_list:
            cs_v = [c for c in classes if c in m10[v]]
            mv = [truncated_meanpt(pt_e[:-1], pt_e[1:], np.array(m10[v][c][f"spec_{sp}"])) for c in cs_v]
            xc = [np.mean(cls_bounds(c)) for c in cs_v]
            ax.plot(xc, mv, "-o", ms=4, color=M10_COLOR[v], label=M10_LABEL[v])
            res["meanpt_0.4_3"][sp][v] = dict(zip(cs_v, mv))
        ax.set_xlabel("centrality (%)"); ax.set_title(names[sp], fontsize=12)
        # 0-5 % spectra ratio model / data
        col = t.column(0, CENTRALITY="0.0-5.0")
        sel = (t.xlo >= 0.2) & (t.xhi <= 3.0)
        for v in mv_list:
            if "0-5%" not in m10[v]:
                continue
            spec = np.array(m10[v]["0-5%"][f"spec_{sp}"])
            mvals = np.array([np.mean(spec[(pt_e[:-1] >= np.floor(lo * 10) / 10 - 1e-9) & (pt_e[1:] <= max(np.ceil(hi * 10) / 10, np.floor(lo * 10) / 10 + 0.1) + 1e-9)])
                              for lo, hi in zip(t.xlo[sel], t.xhi[sel])])
            res["spectra_ratio_0-5"].setdefault(sp, {})[v] = {"pt": t.x[sel].tolist(), "ratio": (mvals / col.y[sel]).tolist(),
                                                               "data_rel_err": (col.total[sel] / col.y[sel]).tolist()}
    axs[0].set_ylabel(r"$\langle p_{\rm T}\rangle$ in 0.4-3 GeV/$c$ (GeV/$c$)"); axs[0].legend(fontsize=8)
    fig.suptitle("truncated mean transverse momentum, |y| < 0.5 (no extrapolation on either side)", fontsize=11)
    fig.tight_layout(); save_figure(fig, FIG / "data_meanpt"); plt.close(fig)
    # spectra ratio figure
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2), sharey=True)
    for ax, sp in zip(axs, ("pi", "K", "p")):
        r = res["spectra_ratio_0-5"][sp]
        e = np.array(r["nominal"]["data_rel_err"])
        ax.fill_between(r["nominal"]["pt"], 1 - e, 1 + e, color="0.85", label="ALICE uncertainty")
        for v in [x for x in r if x in M10_COLOR]:
            ax.plot(r[v]["pt"], r[v]["ratio"], "-", color=M10_COLOR[v], label=M10_LABEL[v])
        ax.axhline(1, color="k", lw=0.8); ax.set_xlabel(r"$p_{\rm T}$ (GeV/$c$)"); ax.set_title(f"{sp}, 0-5 %", fontsize=11)
        ax.set_ylim(0, 3)
    axs[0].set_ylabel("MUSIC / ALICE"); axs[0].legend(fontsize=8)
    fig.tight_layout(); save_figure(fig, FIG / "data_spectra_ratio"); plt.close(fig)
    out["D_identified"] = res
    print("\nD  identified hadrons (0-5 %):")
    for key in ("K/pi", "p/pi"):
        r = res["ratios"][key]
        print(f"   {key} 0-5 % / 50-60 %: ALICE {r['data']['0-5%'][0]:.3f} / {r['data']['50-60%'][0]:.3f}  "
              + "  ".join(f"{v} {r[v].get('0-5%', np.nan):.3f} / {r[v].get('50-60%', np.nan):.3f}" for v in M10_VARIANTS)
              + f"  Angantyr {r['angantyr']['0-5%']:.3f}")
    for sp in ("pi", "K", "p"):
        r = res["meanpt_0.4_3"][sp]
        print(f"   <pT>(0.4-3) {sp:<2} 0-5 % / 50-60 %: ALICE {r['data']['0-5%']:.3f} / {r['data']['50-60%']:.3f}  "
              + "  ".join(f"{v} {r[v].get('0-5%', np.nan):.3f} / {r[v].get('50-60%', np.nan):.3f}" for v in r if v != "data"))


# ===========================================================================
def m9_merged(m9, ncoll, lo, hi, key):
    """N_coll-weighted R_AA (or v2) of the model classes inside [lo, hi];
    None if the model's classes do not cover [lo, hi]."""
    idx = [i for i, c in enumerate(m9["classes"]) if cls_bounds(c)[0] >= lo and cls_bounds(c)[1] <= hi]
    cover = sum(cls_bounds(m9["classes"][i])[1] - cls_bounds(m9["classes"][i])[0] for i in idx)
    if not idx or abs(cover - (hi - lo)) > 1e-6:
        return None, []
    w = np.array([ncoll[m9["classes"][i]] for i in idx])
    return {name: np.sum([w[k] * np.array(m[key][i]) for k, i in enumerate(idx)], axis=0) / w.sum()
            for name, m in m9["models"].items()}, [m9["classes"][i] for i in idx]


def _ncoll():
    gl = load("results/tables/m06/m06_glauber_summary.json")["pbpb"]["centrality_b_order"]
    ncoll = {c["class"]: c["ncoll"] for c in gl}
    ncoll["0-5%"] = (1 * ncoll["0-1%"] + 3 * ncoll["1-4%"] + 1 * ncoll["4-5%"]) / 5
    return ncoll


def _loss_sources():
    return [(lab, load(f), stem) for lab, f, stem in LOSS_SOURCES if (ROOT / f).exists()]


def part_E(out, plt):
    ncoll = _ncoll()
    panels = (("0-5%", "data8.yaml"), ("5-10%", "data9.yaml"), ("10-30%", "data10.yaml"),
              ("30-50%", "data11.yaml"), ("50-70%", "data12.yaml"))
    out["E_raa"] = {}
    for label, m9, stem in _loss_sources():
        edges = np.array(m9["pt_edges"]); cen = np.sqrt(edges[1:] * edges[:-1])
        res = {"chi2": {}, "classes": {}}
        fig, axs = plt.subplots(1, 5, figsize=(22, 4.4), sharey=True)
        tot = {}
        for ax, (cls, tf) in zip(axs, panels):
            lo, hi = cls_bounds(cls)
            t = table("ins1496050", tf); d = t.column(0)
            sel = (t.x >= 5.0) & (t.x <= 100.0)
            ax.errorbar(t.x[sel], d.y[sel], yerr=d.total[sel], fmt="ko", ms=3, label="CMS", zorder=5)
            ax.set_xscale("log"); ax.set_title(cls, fontsize=11); ax.set_xlabel(r"$p_{\rm T}$ (GeV/$c$)")
            ax.axhline(1, color="0.6", lw=0.8); ax.set_ylim(0, 1.2)
            mod, used = m9_merged(m9, ncoll, lo, hi, "raa")
            if mod is None:
                ax.text(0.5, 0.5, "model classes\ndo not cover", transform=ax.transAxes, ha="center", color="0.5")
                continue
            res["classes"][cls] = {"model_classes": used}
            for name, r in mod.items():
                m = m9["models"][name]
                base = name.replace(", fluct", "")
                interp = np.interp(np.log(t.x[sel]), np.log(cen), r)
                x2, n = chi2(interp, np.zeros_like(interp), d.y[sel], d.total[sel])
                res["chi2"].setdefault(name, {})[cls] = {"chi2": x2, "ndf": n}
                tot.setdefault(name, [0.0, 0])
                if cls != "0-5%":
                    tot[name][0] += x2; tot[name][1] += n
                ax.step(edges, np.r_[r, r[-1]], where="post", ls="--" if m["fluct"] else "-", color=M9_COLOR[base],
                        lw=1.4, label=name if cls == "0-5%" else None)
        axs[0].set_ylabel(r"charged-hadron $R_{\rm AA}$"); axs[0].legend(fontsize=7, loc="upper left")
        fig.suptitle(label, fontsize=12)
        fig.tight_layout(); save_figure(fig, FIG / f"data_raa{stem}"); plt.close(fig)
        res["chi2_excluding_0-5"] = {k: {"chi2": v[0], "ndf": v[1]} for k, v in tot.items()}
        out["E_raa"][label] = res
        print(f"\nE  [{label}] CMS R_AA(pT), 5-100 GeV/c, chi2/ndf over the classes the model covers except 0-5 %:")
        for k, v in sorted(res["chi2_excluding_0-5"].items(), key=lambda kv: kv[1]["chi2"]):
            c05 = res["chi2"][k]["0-5%"]
            print(f"   {k:<20} {v['chi2']:7.1f}/{v['ndf']}    (0-5 %: {c05['chi2']:.1f}/{c05['ndf']})")


def part_F(out, plt):
    ncoll = _ncoll()
    panels = (("10-20%", "data3.yaml"), ("20-30%", "data4.yaml"), ("30-40%", "data5.yaml"),
              ("40-50%", "data6.yaml"), ("50-60%", "data7.yaml"))
    out["F_highpt_v2"] = {}
    for label, m9, stem in _loss_sources():
        edges = np.array(m9["pt_edges"]); cen = np.sqrt(edges[1:] * edges[:-1])
        res = {"chi2": {}}
        tot = {}
        fig, axs = plt.subplots(1, 5, figsize=(22, 4.4), sharey=True)
        for ax, (cls, tf) in zip(axs, panels):
            lo, hi = cls_bounds(cls)
            t = table("ins1511868", tf); d = t.column(0)
            ax.errorbar(t.x, d.y, yerr=d.total, fmt="ko", ms=3, label=r"CMS $v_2\{{\rm SP}\}$", zorder=5)
            ax.axvspan(1, 10, color="0.93", zorder=0)
            ax.set_xscale("log"); ax.set_xlim(1, 100); ax.set_title(cls, fontsize=11); ax.set_xlabel(r"$p_{\rm T}$ (GeV/$c$)")
            mod, _ = m9_merged(m9, ncoll, lo, hi, "v2")
            if mod is None:
                continue
            sel = (t.x >= 10) & (t.x <= 100)
            for name, r in mod.items():
                m = m9["models"][name]
                base = name.replace(", fluct", "")
                interp = np.interp(np.log(t.x[sel]), np.log(cen), r)
                x2, n = chi2(interp, np.zeros_like(interp), d.y[sel], d.total[sel])
                res["chi2"].setdefault(name, {})[cls] = {"chi2": x2, "ndf": n}
                tot.setdefault(name, [0.0, 0]); tot[name][0] += x2; tot[name][1] += n
                ax.step(edges, np.r_[r, r[-1]], where="post", ls="--" if m["fluct"] else "-", color=M9_COLOR[base],
                        lw=1.4, label=name if cls == "10-20%" else None)
        axs[0].set_ylabel(r"$v_2$"); axs[0].legend(fontsize=7)
        fig.suptitle(label, fontsize=12)
        fig.tight_layout(); save_figure(fig, FIG / f"data_highpt_v2{stem}"); plt.close(fig)
        res["chi2_total_10_100"] = {k: {"chi2": v[0], "ndf": v[1]} for k, v in tot.items()}
        out["F_highpt_v2"][label] = res
        print(f"\nF  [{label}] CMS v2{{SP}}, 10-100 GeV/c, 10-60 %, chi2/ndf:")
        for k, v in sorted(res["chi2_total_10_100"].items(), key=lambda kv: kv[1]["chi2"]):
            print(f"   {k:<20} {v['chi2']:7.1f}/{v['ndf']}")


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    apply_style()
    TAB.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
    out = {"conventions": "data stat (+) sys in quadrature, points treated as uncorrelated; model stat added where known",
           "sources": {}}
    parts = [("A", part_A, ["ins1410589"]), ("B", part_B, ["ins1419244"]), ("C", part_C, ["ins1419244"]),
             ("D", part_D, ["ins1759506"]), ("E", part_E, ["ins1496050"]), ("F", part_F, ["ins1511868"])]
    for tag, fn, recs in parts:
        try:
            for r in recs:
                p = provenance(r)
                out["sources"][r] = {"arxiv": p["arxiv"], "journal": p["journal"], "experiment": p["experiment"],
                                     "hepdata_version": p["hepdata"]["version"], "archive_sha256": p["archive_sha256"]}
            fn(out, plt)
        except MissingData as exc:
            print(f"\n{tag}  skipped: {exc}")
    (TAB / "pbpb_comparison.json").write_text(json.dumps(out, indent=1, default=float))
    print(f"\n-> {(TAB / 'pbpb_comparison.json').relative_to(ROOT)}, figures in {FIG.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
