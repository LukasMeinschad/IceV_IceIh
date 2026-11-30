#!/usr/bin/env python3
"""Calculated IR spectra (HSEsol-D3, harmonic) of several ice phases in one figure, stacked, with a
band-maximum table.  Phases are either a topology set (directory with analysis/energies.csv and
modes.csv, Boltzmann-weighted) or a single CRYSTAL frequency output (ordered structure).

    python plot_phases_calc.py "Ih:../crystal_calcs/iceih/topologies/hsesol_d3" \
        "XIII (ordered V):../crystal_calcs/iceXIII/hsesol_d3/freq/xiii.out" \
        "VI:../crystal_calcs/iceVI/topologies/hsesol_d3" -o out.png
"""
import argparse
import csv
import os

import numpy as np

from analyze_spectra import broaden, parse_freq

GRID = np.arange(300.0, 4100.0, 1.0)
REG = {"O-H stretch": (2900, 3700), "bend": (1550, 1800), "librations": (450, 1150)}
EXP = {"Ih": {"O-H stretch": 3220, "bend": 1650, "librations": 840},     # Bertie & Whalley 1964 Table I
       "VI": {"O-H stretch": 3240, "bend": 1648, "librations": 583}}     # Bertie et al. 1968 (digitised)
COLORS = ["#2a78d6", "#1baf7a", "#c0392b", "#6250d6", "#eda100"]


def spectrum(path, fwhm, temp):
    if os.path.isdir(path):
        an = os.path.join(path, "analysis")
        en = {int(r["id"]): float(r[f"population_{temp:g}K"]) for r in csv.DictReader(open(os.path.join(an, "energies.csv")))}
        modes = {}
        for r in csv.DictReader(open(os.path.join(an, "modes.csv"))):
            f = float(r["freq_cm-1"])
            if r["IR"] == "A" and f > 1:
                modes.setdefault(int(r["id"]), []).append((f, float(r["intensity_km/mol_H2O"])))
        ids = [i for i in modes if i in en]
        w = {i: en[i] / sum(en[j] for j in ids) for i in ids}
        y = sum(w[i] * broaden(np.array([a for a, b in modes[i]]), np.array([b for a, b in modes[i]]), GRID, fwhm)
                for i in ids)
        return y, f"{len(ids)} topologies, Boltzmann {temp:g} K"
    r = parse_freq(path)
    fr = np.array([m["freq"] for m in r["modes"]])
    ii = np.array([m["intensity"] for m in r["modes"]]) / r["n_H2O"]
    ok = fr > 1
    return broaden(fr[ok], ii[ok], GRID, fwhm), "ordered structure"


def bmax(y, lo, hi):
    s = (GRID >= lo) & (GRID <= hi)
    return GRID[s][np.argmax(y[s])]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("phases", nargs="+", metavar="LABEL:PATH")
    p.add_argument("--fwhm", type=float, default=30.0)
    p.add_argument("--temp", type=float, default=108.0)
    p.add_argument("-o", "--out", required=True)
    a = p.parse_args()
    data = []
    for item in a.phases:
        lab, _, path = item.partition(":")
        y, note = spectrum(path, a.fwhm, a.temp)
        data.append((lab, y / y[(GRID >= 2900) & (GRID <= 3700)].max(), note))
    rows = [[n] + [f"{bmax(y, *REG[n]):.0f}" + (f" ({EXP[lab.split()[0]][n]})" if lab.split()[0] in EXP else "")
                   for lab, y, _ in data] for n in REG]
    for r in rows:
        print(r)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.linewidth": 1.0, "xtick.direction": "in",
                         "ytick.direction": "in", "xtick.top": True, "ytick.right": True})
    fig = plt.figure(figsize=(10, 8.5), dpi=200)
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 0.32], hspace=0.22)
    ax = fig.add_subplot(gs[0])
    n = len(data)
    for k, (lab, y, note) in enumerate(data):
        off = (n - 1 - k) * 1.15
        ax.plot(GRID, y + off, color=COLORS[k % 5], lw=1.6)
        ax.text(2600, off + 0.45, f"ice {lab}\n{note}", color=COLORS[k % 5], fontsize=10.5, va="center")
    for lo, hi in REG.values():
        pass
    ax.set_xlim(4000, 400)
    ax.set_yticks([])
    ax.minorticks_on()
    ax.tick_params(axis="y", which="both", left=False, right=False)
    ax.set_xlabel(r"wavenumber (cm$^{-1}$)")
    ax.set_title(f"Calculated IR spectra, HSEsol-D3 harmonic, unscaled, FWHM {a.fwhm:g} cm$^{{-1}}$", fontsize=11.5)
    tb = fig.add_subplot(gs[1])
    tb.axis("off")
    t = tb.table(cellText=rows, colLabels=["band max. (cm$^{-1}$)"] + [f"ice {lab}" for lab, _, _ in data],
                 loc="center", cellLoc="center")
    t.auto_set_font_size(False)
    t.set_fontsize(10.5)
    t.scale(1, 1.9)
    tb.text(0.5, -0.05, "calculated (experiment); exp: Bertie & Whalley 1964 (Ih), Bertie et al. 1968 (VI)",
            transform=tb.transAxes, ha="center", va="top", fontsize=9, color="#3d3d3a")
    fig.savefig(a.out, bbox_inches="tight")
    print("written", a.out)


if __name__ == "__main__":
    main()
