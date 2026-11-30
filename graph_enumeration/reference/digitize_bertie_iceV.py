#!/usr/bin/env python3
"""Digitise the H2O curve (upper diagram) of Fig. 4 of J.E. Bertie, E. Whalley,
"Infrared spectra of ices II, III, and V in the range 4000 to 350 cm-1",
J. Chem. Phys. 40, 1646 (1964): H2O ice V, mull in isopentane, ~100 K.

Calibration (pixel coordinates of the 1277 x 737 image bertie_whalley_1964_iceV_fig4.png):
  upper frame: y = 34 px -> 0 % transmission, y = 360 px -> 100 %
  left part : x = 482 px -> 4000 cm-1, x = 804 px -> 2000 cm-1 (ticks every 400 cm-1, 64.4 px)
  right part: x = 804 px -> 2000 cm-1, ticks every 200 cm-1 at 857, 909, 960, 1011.5, 1063, 1115,
              1166.5, 1220 px (1800 ... 400 cm-1), i.e. 51.9 px per 200 cm-1
Segments of the solid ice curve (the dotted isopentane bands are skipped by the continuity window):
  a  4000-3080 cm-1, b  2800-2000 cm-1 (3080-2800 is covered by isopentane),
  c  2000-~800 cm-1 (1560-1340 dashed in the paper: uncertain, interpolated across),
  d  ~760-310 cm-1, recorded on a different scale (the step at 800-700 cm-1 in the figure), so its
     absolute absorbance is not continuous with c; it is written as its own segment.
Output: bertie_whalley_1964_iceV_fig4_H2O.csv (wavenumber, transmission %, absorbance, segment)

    python digitize_bertie_iceV.py bertie_whalley_1964_iceV_fig4.png [--check overlay.png]
"""
import argparse
import os

import numpy as np
from PIL import Image, ImageDraw

from digitize_bertie_iceVI import trace

Y0, Y100 = 34.0, 360.0
TICKS_R = np.array([804, 857, 909, 960, 1011.5, 1063, 1115, 1166.5, 1220])
NU_R = np.array([2000, 1800, 1600, 1400, 1200, 1000, 800, 600, 400])
SEGMENTS = [("a", 484, 631, 186), ("b", 681, 803, 255), ("c", 806, 966, 269), ("c", 980, 1132, 268),
            ("d", 1148, 1243, 156)]
DASHED = (917, 980)      # 1560-1340 cm-1: dashed (uncertain) in the paper


def trace_under(img, x0, x1, yseed, thr=110, win=7):
    """follow the ice curve below the isopentane bands: in each column take the LOWEST dark pixel run
    (largest y) within the window around the extrapolated position; the bands rise above the curve."""
    pts, xl, yl, slope = {}, x0 - 1, yseed, 0.0
    for x in range(x0, x1 + 1):
        ypred = yl + slope * (x - xl)
        col = img[:, x]
        idx = [y for y in range(int(ypred - win - 2 * abs(slope)), int(ypred + win + 2 * abs(slope)) + 1)
               if 40 <= y <= 355 and col[y] < thr]
        if not idx:
            continue
        # runs; keep the lowest one
        runs, cur = [], [idx[0]]
        for y in idx[1:]:
            if y - cur[-1] <= 1:
                cur.append(y)
            else:
                runs.append(cur)
                cur = [y]
        runs.append(cur)
        c = float(np.mean(runs[-1]))
        pts[x] = c
        xs = [k for k in sorted(pts) if k >= x - 8]
        if len(xs) >= 3:
            slope = float(np.polyfit(xs, [pts[k] for k in xs], 1)[0])
        xl, yl = x, c
    return pts


def nu(x):
    if x <= 804:
        return 4000.0 - (x - 482.0) * 2000.0 / (804.0 - 482.0)
    p = np.polyfit(TICKS_R, NU_R, 1)
    return float(np.polyval(p, x))


def trans(y):
    return 100.0 * (y - Y0) / (Y100 - Y0)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("image")
    p.add_argument("--check")
    a = p.parse_args()
    img = np.array(Image.open(a.image).convert("L")).astype(float)
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "bertie_whalley_1964_iceV_fig4_H2O.csv")
    allpts = []
    with open(out, "w") as fh:
        fh.write("# Digitised from Bertie & Whalley, J. Chem. Phys. 40, 1646 (1964), Fig. 4 upper diagram:\n"
                 "# H2O ice V, mull in isopentane, ~100 K. Segment d (< ~760 cm-1) is on a different scale.\n")
        fh.write("wavenumber_cm-1,transmission_percent,absorbance,segment\n")
        for k, (name, x0, x1, ys) in enumerate(SEGMENTS):
            pts = (trace_under(img, x0, x1, ys) if k == 3 else trace(img, x0, x1, ys, (40, 355), thr=110, win=6))
            for x in sorted(pts):
                t = trans(pts[x])
                seg = name + ("_uncertain" if DASHED[0] <= x <= DASHED[1] else "")
                fh.write(f"{nu(x):.1f},{t:.2f},{-np.log10(max(t, 0.5) / 100):.4f},{seg}\n")
            print(f"segment {name}: {len(pts)} points, {nu(min(pts)):.0f}-{nu(max(pts)):.0f} cm-1")
            allpts += [(x, y, k) for x, y in pts.items()]
    print("written", out)
    if a.check:
        im = Image.open(a.image).convert("RGB")
        W, H = im.size
        im = im.resize((2 * W, 2 * H), Image.NEAREST)
        d = ImageDraw.Draw(im)
        col = [(230, 0, 0), (0, 140, 255), (0, 170, 0), (255, 140, 0), (200, 0, 200)]
        for x, y, k in allpts:
            d.ellipse([2 * x - 2, 2 * y - 2, 2 * x + 2, 2 * y + 2], fill=col[k])
        im.crop((2 * 470, 2 * 25, 2 * 1260, 2 * 370)).save(a.check)


if __name__ == "__main__":
    main()
