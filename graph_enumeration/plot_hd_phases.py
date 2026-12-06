#!/usr/bin/env python3
"""H2O vs. D2O for several ice phases: Boltzmann-weighted calculated IR spectra (HSEsol-D3, harmonic) of the
topologies finished in both the H2O and the D2O set, and a table of band centres and H/D ratios
(with experimental ratios where known).

    python plot_hd_phases.py "Ih:../crystal_calcs/iceih/topologies/hsesol_d3:../crystal_calcs/iceih/topologies/hsesol_d3_D2O" \
        "VI:../crystal_calcs/iceVI/topologies/hsesol_d3:../crystal_calcs/iceVI/topologies/hsesol_d3_D2O" -o out.png
"""
import argparse
import csv
import os

import numpy as np

from analyze_spectra import broaden

GRID = np.arange(100.0, 4000.0, 1.0)
# band: (H2O window, D2O window)
BANDS = {"stretch": ((2900, 3700), (2100, 2750)), "bend": ((1550, 1800), (1150, 1320)),
         "librations": ((450, 1200), (330, 950)), "translations": ((150, 330), (150, 330))}
# experimental band maxima H2O / D2O (cm-1): Bertie & Whalley 1964 (Ih: Table I; V: Table III, strongest bands)
EXP = {"Ih": {"stretch": (3220, 2425), "bend": (1650, 1210), "librations": (840, 640)},
       "V": {"stretch": (3250, 2385), "bend": (1680, 1225)}}
COL = {"H2O": "#2a78d6", "D2O": "#eb6834"}


def modes(path):
    out = {}
    for r in csv.DictReader(open(os.path.join(path, "analysis", "modes.csv"))):
        f = float(r["freq_cm-1"])
        if r["IR"] == "A" and f > 1:
            out.setdefault(int(r["id"]), []).append((f, float(r["intensity_km/mol_H2O"])))
    return out


def centre(y, lo, hi):
    s = (GRID >= lo) & (GRID <= hi)
    return (GRID[s] * y[s]).sum() / y[s].sum()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("phases", nargs="+", metavar="LABEL:H2O_DIR:D2O_DIR")
    p.add_argument("--temp", type=float, default=108.0)
    p.add_argument("--fwhm", type=float, default=30.0)
    p.add_argument("-o", "--out", required=True)
    a = p.parse_args()

    res = []
    for item in a.phases:
        lab, hdir, ddir = item.split(":")
        mh, md = modes(hdir), modes(ddir)
        pop = {int(r["id"]): float(r[f"population_{a.temp:g}K"])
               for r in csv.DictReader(open(os.path.join(hdir, "analysis", "energies.csv")))}
        ids = sorted(set(mh) & set(md) & set(pop))
        tot = sum(pop[i] for i in ids)
        w = {i: pop[i] / tot for i in ids}
        sp = lambda m: sum(w[i] * broaden(np.array([x for x, y in m[i]]), np.array([y for x, y in m[i]]), GRID,
                                          a.fwhm) for i in ids)
        yh, yd = sp(mh), sp(md)
        cen = {b: (centre(yh, *wh), centre(yd, *wd)) for b, (wh, wd) in BANDS.items()}
        res.append((lab, ids, tot, yh, yd, cen))
        print(f"ice {lab}: {len(ids)} topologies in both sets (Boltzmann weight covered {tot:.2f})")
        for b, (ch, cd) in cen.items():
            e = EXP.get(lab, {}).get(b)
            es = f"   exp {e[0]}/{e[1]} = {e[0] / e[1]:.3f}" if e else ""
            print(f"  {b:12s} {ch:7.0f} {cd:7.0f}  H/D {ch / cd:.3f}{es}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.linewidth": 1.0, "xtick.direction": "in",
                         "ytick.direction": "in", "xtick.top": True, "ytick.right": True})
    n = len(res)
    fig = plt.figure(figsize=(7.5 * n, 8.2), dpi=200)
    gs = fig.add_gridspec(2, n, height_ratios=[1, 0.5], hspace=0.28, wspace=0.08)
    for j, (lab, ids, tot, yh, yd, cen) in enumerate(res):
        ax = fig.add_subplot(gs[0, j])
        top = max(yh.max(), yd.max())
        ax.plot(GRID, yh / top, color=COL["H2O"], lw=1.6, label="H$_2$O")
        ax.plot(GRID, yd / top, color=COL["D2O"], lw=1.6, label="D$_2$O")
        ax.set_xlim(4000, 100)
        ax.set_ylim(0, 1.1)
        ax.set_yticks([])
        ax.minorticks_on()
        ax.set_xlabel(r"wavenumber (cm$^{-1}$)")
        ax.set_title(f"ice {lab}  ({len(ids)} topologies, Boltzmann {a.temp:g} K)", fontsize=12, loc="left")
        ax.legend(loc="upper left", frameon=False)
    tb = fig.add_subplot(gs[1, :])
    tb.axis("off")
    head = ["band"] + sum([[f"{lab} H$_2$O", f"{lab} D$_2$O", f"{lab} H/D"] for lab, *_ in res], []) + ["exp H/D (Ih)"]
    rows = []
    for b in BANDS:
        r = [b]
        for lab, ids, tot, yh, yd, cen in res:
            ch, cd = cen[b]
            r += [f"{ch:.0f}", f"{cd:.0f}", f"{ch / cd:.3f}"]
        e = EXP["Ih"].get(b)
        r.append(f"{e[0] / e[1]:.3f}" if e else "–")
        rows.append(r)
    t = tb.table(cellText=rows, colLabels=head, loc="center", cellLoc="center")
    t.auto_set_font_size(False)
    t.set_fontsize(10)
    t.scale(1, 1.8)
    tb.text(0.5, -0.04, f"calculated: intensity-weighted band centres (cm$^{{-1}}$), HSEsol-D3 harmonic, FWHM {a.fwhm:g} cm$^{{-1}}$; "
            "exp: Bertie & Whalley 1964, band maxima", transform=tb.transAxes, ha="center", va="top", fontsize=9,
            color="#3d3d3a")
    fig.savefig(a.out, bbox_inches="tight")
    print("written", a.out)


if __name__ == "__main__":
    main()
