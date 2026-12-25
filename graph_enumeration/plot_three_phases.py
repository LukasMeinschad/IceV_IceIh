#!/usr/bin/env python3
"""Ice Ih, ice V and ice VI side by side: Bertie's IR spectra against the calculated (HSEsol-D3, harmonic)
spectra, plus a table of band maxima.  Each calculated spectrum is either a topology set (Boltzmann-
weighted, analysis/energies.csv + modes.csv) or a single frequency output (e.g. ice XIII).

    python plot_three_phases.py --ih ../crystal_calcs/iceih/topologies/hsesol_d3 \
        --v ../crystal_calcs/iceXIII/hsesol_d3/freq/xiii.out --v-label "ice XIII (ordered ice V)" \
        --vi ../crystal_calcs/iceVI/topologies/hsesol_d3 -o out.png
"""
import argparse
import csv
import os

import numpy as np

from plot_atr_vs_bertie import read_bertie, BERTIE
from plot_phases_calc import GRID, spectrum

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "reference")
REG = {"O-H stretch": (2900, 3700), "bend": (1550, 1800), "librations": (450, 1150)}
EXP = {"Ih": {"O-H stretch": 3220, "bend": 1650, "librations": 840},   # Bertie & Whalley 1964a, Table I
       "V": {"O-H stretch": 3250, "bend": 1680, "librations": 730},    # Bertie & Whalley 1964b, Table III
       "VI": {"O-H stretch": 3240, "bend": 1648, "librations": 583}}   # Bertie et al. 1968, digitised maxima


def bmax(y, lo, hi):
    s = (GRID >= lo) & (GRID <= hi)
    return GRID[s][np.argmax(y[s])]


def centre(y, lo, hi):
    s = (GRID >= lo) & (GRID <= hi)
    return (GRID[s] * y[s]).sum() / y[s].sum()


def exp_curves():
    """per phase: list of (x, y, dashed) segments, normalised (0 at the minimum, 1 at the stretch maximum)"""
    out = {}
    segs = read_bertie(BERTIE)
    allx = np.concatenate([[q[0] for q in s] for s in segs])
    ally = np.concatenate([[q[1] for q in s] for s in segs])
    b0, b1 = ally[(allx >= 400)].min(), ally[(allx >= 2900) & (allx <= 3700)].max()
    out["Ih"] = []
    for s in segs:
        x = np.array([q[0] for q in s])
        y = (np.array([q[1] for q in s]) - b0) / (b1 - b0)
        unc = np.array([q[2] != "" for q in s])
        out["Ih"] += [(np.where(~unc, x, np.nan), np.where(~unc, y, np.nan), False),
                      (np.where(unc, x, np.nan), np.where(unc, y, np.nan), True)]
    # ice V: segments a-c on one scale, d (< 760 cm-1) rescaled to join c at the top of the libration band
    rows = [l.strip().split(",") for l in open(os.path.join(REF, "bertie_whalley_1964_iceV_fig4_H2O.csv"))
            if l[0].isdigit()]
    segv = {}
    for nu, t, A, sg in rows:
        segv.setdefault(sg, []).append((float(nu), float(A)))
    ab = {k: np.array(sorted(v)) for k, v in segv.items()}
    d = ab.pop("d")
    c = ab["c"]
    d[:, 1] += c[np.argmin(c[:, 0]), 1] - d[np.argmax(d[:, 0]), 1]   # equal absorbance at the junction
    # dashed (uncertain) region 1560-1340 cm-1: straight line, as drawn in the paper
    u = ab.pop("c_uncertain")
    up = u[np.argmax(u[:, 0])]
    lo = c[c[:, 0] < 1340]
    lo = lo[np.argmax(lo[:, 0])]
    ab["c_uncertain"] = np.array([lo, up])
    ab["d"] = d
    allA = np.concatenate([v[:, 1] for v in ab.values()])
    allN = np.concatenate([v[:, 0] for v in ab.values()])
    a0, a1 = allA[allN >= 400].min(), allA[(allN >= 2900) & (allN <= 3700)].max()
    out["V"] = [(v[:, 0], (v[:, 1] - a0) / (a1 - a0), "uncertain" in k) for k, v in sorted(ab.items())]
    r = [l.split(",") for l in open(os.path.join(REF, "bertie_1968_iceVI_fig1_H2O_propylene.csv")) if l[0].isdigit()]
    x = np.array([float(u) for u, v in r])
    y = np.array([float(v) for u, v in r])
    o = np.argsort(x)
    x, y = x[o], y[o]
    s = x >= 400
    out["VI"] = [(x, (y - y[s].min()) / (y[(x >= 2900) & (x <= 3700)].max() - y[s].min()), False)]
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ih", required=True)
    p.add_argument("--v", required=True)
    p.add_argument("--v-label", default="ice V")
    p.add_argument("--vi", required=True)
    p.add_argument("--temp", type=float, default=108.0)
    p.add_argument("--fwhm", type=float, default=30.0)
    p.add_argument("-o", "--out", required=True)
    a = p.parse_args()
    calc = {}
    for ph, path in (("Ih", a.ih), ("V", a.v), ("VI", a.vi)):
        y, note = spectrum(path, a.fwhm, a.temp)
        calc[ph] = (y / y[(GRID >= 2900) & (GRID <= 3700)].max(), note)
    ex = exp_curves()
    rows = []
    for n, (lo, hi) in REG.items():
        # bend: intensity-weighted centre (the calculated bend bands have several sub-peaks of similar
        # height, so a maximum would pick one of them at random); stretch, librations: maxima
        f = centre if n == "bend" else bmax
        rows.append([n + (" (centre)" if n == "bend" else "")] +
                    sum([[f"{EXP[ph][n]}", f"{f(calc[ph][0], lo, hi):.0f}"] for ph in ("Ih", "V", "VI")], []))
    for r in rows:
        print(r)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.linewidth": 1.0, "xtick.direction": "in",
                         "ytick.direction": "in", "xtick.top": True, "ytick.right": True})
    fig = plt.figure(figsize=(17, 8), dpi=200)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.38], hspace=0.3, wspace=0.07)
    titles = {"Ih": "ice Ih", "V": "ice V", "VI": "ice VI"}
    clab = {"Ih": f"calc. ice Ih ({calc['Ih'][1]})", "V": f"calc. {a.v_label}",
            "VI": f"calc. ice VI ({calc['VI'][1]})"}
    elab = {"Ih": "Bertie & Whalley 1964", "V": "Bertie & Whalley 1964", "VI": "Bertie, Labbé & Whalley 1968"}
    for j, ph in enumerate(("Ih", "V", "VI")):
        ax = fig.add_subplot(gs[0, j])
        for k, (x, y, dashed) in enumerate(ex[ph]):
            ax.plot(x, y, color="#c0392b", lw=1.4 if dashed else 1.8, ls="--" if dashed else "-",
                    label=f"exp. ({elab[ph]})" if k == 0 else None)
        ax.plot(GRID, calc[ph][0], color="black", lw=1.5, label=clab[ph])
        ax.set_xlim(4000, 400)
        ax.set_ylim(-0.04, 1.2)
        ax.minorticks_on()
        ax.set_xlabel(r"wavenumber (cm$^{-1}$)")
        ax.set_title(titles[ph], fontsize=12.5, fontweight="bold", loc="left")
        ax.legend(loc="upper left", frameon=False, fontsize=8.8)
        if j == 0:
            ax.set_ylabel("normalised absorbance")
        else:
            ax.tick_params(labelleft=False)
    tb = fig.add_subplot(gs[1, :])
    tb.axis("off")
    t = tb.table(cellText=rows, colLabels=["band max. (cm$^{-1}$)", "Ih exp", "Ih calc", "V exp",
                                           "XIII calc" if "XIII" in a.v_label else "V calc", "VI exp", "VI calc"],
                 loc="center", cellLoc="center")
    t.auto_set_font_size(False)
    t.set_fontsize(10.5)
    t.scale(1, 1.9)
    fig.text(0.5, 0.02, f"HSEsol-D3 harmonic, unscaled, FWHM {a.fwhm:g} cm$^{{-1}}$; exp. band maxima from Bertie & Whalley "
             "Tables (Ih, V) and the digitised curve (VI); ice V below ~760 cm$^{-1}$ recorded on another scale "
             "(joined at the band top)", ha="center", fontsize=8.5, color="#3d3d3a")
    fig.savefig(a.out, bbox_inches="tight")
    print("written", a.out)


if __name__ == "__main__":
    main()
