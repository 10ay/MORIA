#!/usr/bin/env python
"""
MODULE 03 (CMD) for the Roman/WFI data, after MORIA's reduce.cmd_diagram().

Reads the MATCHUP files of the XYM module (copied into this directory), which
have the same stars in the same order (F146 is the master list and the other
filters were run against it with "xym2bar I"), with the target moved to the
first line of each by hand.  Two filters are enough:

    MATCHUP.F146.XYM.02   master filter; plays the part of F814W ("I")
    MATCHUP.<F2>.XYM.02   color filter (F087 or F213); plays the part of
                          F606W ("V"): its magnitude goes in the "V" column
                          of the output lists
    MATCHUP.<F3>.XYM.02   the other one, if it is here; only plotted

The color filter is F087 if MATCHUP.F087.XYM.02 is here and F213 otherwise
(--color-filter picks it).  The color is always blue minus red:
F087 - F146 with F087, F146 - F213 with F213.

A magnitude of 0 in a MATCHUP file means the star was measured in fewer than
80% of the exposures of that filter; those stars are left out of the CMDs and
of every list.

Selections (all relative to the target, color as above):

    PSF ("SIM") stars   F146 from F146_targ - --dmag-bright to F146_targ +
                        --dmag-faint (both default --dmag), not brighter than
                        --mag-limit (saturation), |col - col_targ| < --dcol
                        and within --radius pix of the target, and no other
                        measured star (F146 mag != 0) within --isolation pix
    reference stars     |col - col_targ| < --dcol, F146 and F2 within
                        --ref-dmag of the target, within --radius
    calibration stars   |F146 - --cal-mag| < --cal-dmag and
                        |col - col_targ| < --cal-dcol, within --cal-radius

Outputs (same names and columns as MORIA, F146 in the "I" column and F2 in
the "V" column):

    NEARBY_SIM_STARS.XYIVB_targ   x y m146 mF2 upsf  (target first, upsf=0)
    NEARBY_REF_STARS.XYIVB_targ   x y m146 mF2       (target not included)
    NOTFAR_CAL_STARS.XYIVB_targ   x y m146 mF2 upsf iM  (iM = MATCHUP line)
    show_cmd_targ.pdf             the CMDs, the selected stars on the F146 stack
    show_cmd_Cal.pdf              CMD and positions of the calibration stars
    NEARBY_SIM_STARS.reg          DS9 regions (physical = MATCHUP coordinates)
                                  for ../01.XYM/F146/outputq.fits

Full-chip images: the CMDs show every star of the chip, the position panels
only the region around the target (the --radius / --cal-radius circle).

MORIA's PSF-outlier code takes at most 40 PSF stars and wants at least 20;
the script warns if the PSF list is outside of that range.

usage:
    python cmd_diagram.py                         # the defaults
    python cmd_diagram.py --dmag 2.0 --dcol 0.5   # looser magnitude window
    python cmd_diagram.py --dmag-bright 2.5 --dmag-faint 0.5   # brighter PSF stars
    python cmd_diagram.py --color-filter F213    # F146-F213 even with F087 here
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.visualization import ImageNormalize, AsinhStretch, PercentileInterval

import smplotlib

MASTER = "F146"
OTHERS = ("F087", "F213")               # possible color filters, preferred first
STACK = next((p for p in (Path("../01.XYM/F146/outputq.fits"),
                          Path("../XYM/F146/outputq.fits")) if p.is_file()),
             Path("../01.XYM/F146/outputq.fits"))


def matchup(f):
    return Path(f"MATCHUP.{f}.XYM.02")


def read_matchup(path):
    """x, y, mag and star ID of every star line of a MATCHUP file."""
    x, y, m, ids = [], [], [], []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        cols = s.split()
        x.append(float(cols[0]))
        y.append(float(cols[1]))
        m.append(float(cols[2]))
        ids.append(cols[11])
    return np.array(x), np.array(y), np.array(m), np.array(ids)


def color(f, m_master, m_f):
    """blue minus red of the master and filter f: (values, label)."""
    if int(f[1:]) < int(MASTER[1:]):
        return m_f - m_master, f"{f} - {MASTER}"
    return m_master - m_f, f"{MASTER} - {f}"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--color-filter", choices=OTHERS,
                   help="filter of the color and of the \"V\" column "
                        "(default F087 if its MATCHUP file is here, else F213)")
    p.add_argument("--dmag", type=float, default=1.5,
                   help="PSF stars: F146 window around the target (default 1.5)")
    p.add_argument("--dcol", type=float, default=0.5,
                   help="PSF and reference stars: color window (default 0.5)")
    p.add_argument("--radius", type=float, default=300,
                   help="PSF and reference stars: max distance from the target, "
                        "pix (default 300)")
    p.add_argument("--isolation", type=float, default=10.0,
                   help="PSF stars: reject a candidate with another measured "
                        "star within this many pix (default 10; 0 = no cut)")
    p.add_argument("--dmag-bright", type=float, default=None,
                   help="PSF stars: how much brighter than the target in F146 "
                        "(default --dmag)")
    p.add_argument("--dmag-faint", type=float, default=None,
                   help="PSF stars: how much fainter than the target in F146 "
                        "(default --dmag)")
    p.add_argument("--mag-limit", type=float, default=None,
                   help="PSF stars: no brighter than this F146 mag, to keep out "
                        "saturated stars (default: the brightest measured "
                        "F146 star + 0.3)")
    p.add_argument("--ref-dmag", type=float, default=2.0,
                   help="reference stars: F146 and color-filter window (default 2.0)")
    p.add_argument("--cal-mag", type=float, default=-10.0,
                   help="calibration stars: F146 instrumental mag (default -10)")
    p.add_argument("--cal-dmag", type=float, default=1.5,
                   help="calibration stars: F146 window (default 1.5)")
    p.add_argument("--cal-dcol", type=float, default=1.2,
                   help="calibration stars: color window (default 1.2)")
    p.add_argument("--cal-radius", type=float, default=300,
                   help="calibration stars: max distance from the target (default 300)")
    return p.parse_args()


def main():
    a = parse_args()

    # ---- which filters: the master, the color filter, and maybe a third
    if not matchup(MASTER).is_file():
        sys.exit(f"cmd_diagram: {matchup(MASTER)} is not here")
    here = [f for f in OTHERS if matchup(f).is_file()]
    if a.color_filter:
        if a.color_filter not in here:
            sys.exit(f"cmd_diagram: {matchup(a.color_filter)} is not here")
        f2 = a.color_filter
    elif here:
        f2 = here[0]
    else:
        sys.exit("cmd_diagram: need a second MATCHUP file, "
                 + " or ".join(str(matchup(f)) for f in OTHERS))
    f3 = next((f for f in here if f != f2), None)     # only plotted
    print(f"filters: {MASTER} (master), {f2} (color)"
          + (f", {f3} (only plotted)" if f3 else ""))

    # ---- read the MATCHUP files and check that they line up
    data = {}
    for f in [MASTER, f2] + ([f3] if f3 else []):
        data[f] = read_matchup(matchup(f))
    ids = data[MASTER][3]
    for f in data:
        if len(data[f][3]) != len(ids) or not (data[f][3] == ids).all():
            sys.exit(f"cmd_diagram: {matchup(f)} does not have the same "
                     f"stars in the same order as {matchup(MASTER)}")
    first = [l for l in open(matchup(MASTER))
             if l.strip() and not l.lstrip().startswith("#")][0]
    if "target" not in first:
        print(f"cmd_diagram: WARNING the first star of {matchup(MASTER)} is "
              "not marked #target; it is taken as the target anyway")

    x, y, m146, _ = data[MASTER]          # positions from the master list
    m2 = data[f2][2]
    good = (m146 != 0) & (m2 != 0)        # has a color
    col, clab = color(f2, m146, m2)
    if f3:
        m3 = data[f3][2]
        good3 = (m146 != 0) & (m3 != 0)
        col3, clab3 = color(f3, m146, m3)
    n = np.arange(len(x))                 # 0 = target
    d = np.hypot(x - x[0], y - y[0])

    if not good[0]:
        sys.exit(f"cmd_diagram: the target has no {MASTER} or {f2} magnitude")
    t146, t2, tcol = m146[0], m2[0], col[0]
    print(f"target {ids[0]}: x {x[0]:.3f} y {y[0]:.3f}  {MASTER} {t146:.4f}  "
          f"{f2} {t2:.4f}  {clab} {tcol:.4f}"
          + ((f"  {clab3} {col3[0]:.4f}" if good3[0] else f"  (no {f3})")
             if f3 else ""))
    print(f"stars: {len(x)} in the master list, {good.sum()} with {clab}"
          + (f", {good3.sum()} with {clab3}" if f3 else ""))

    # ---- selections
    cprox = good & (np.abs(col - tcol) < a.dcol)
    # magnitude window of the PSF stars: may reach further to the bright
    # side (PSF stars as bright as the target or brighter), but stops short
    # of the saturated stars (the F146 catalogs end at saturation)
    if a.dmag_bright is None:
        a.dmag_bright = a.dmag
    if a.dmag_faint is None:
        a.dmag_faint = a.dmag
    if a.mag_limit is None:
        a.mag_limit = m146[m146 != 0].min() + 0.3
    mlo = max(t146 - a.dmag_bright, a.mag_limit)
    mhi = t146 + a.dmag_faint
    sim = cprox & (m146 > mlo) & (m146 < mhi) & (d < a.radius)
    sim[0] = True                         # the target heads the list
    # isolation: no other measured star (in the F146 master list, the
    # deepest one) within --isolation pix of a PSF star
    crowded = np.zeros(len(x), dtype=bool)
    if a.isolation > 0:
        meas = np.flatnonzero(m146 != 0)
        tree = cKDTree(np.column_stack([x[meas], y[meas]]))
        for k in np.flatnonzero(sim & (n > 0)):
            nb = [meas[j] for j in tree.query_ball_point([x[k], y[k]], a.isolation)
                  if meas[j] != k]
            if nb:
                crowded[k] = True
                dn = np.hypot(x[nb] - x[k], y[nb] - y[k])
                i = nb[int(np.argmin(dn))]
                print(f"  rejected PSF star {ids[k]} ({x[k]:.1f}, {y[k]:.1f}) {MASTER} "
                      f"{m146[k]:.2f}: {len(nb)} star(s) within {a.isolation:g} pix, "
                      f"nearest {ids[i]} at {dn.min():.2f} pix, {MASTER} {m146[i]:.2f}")
        sim &= ~crowded
    ref = (cprox & (d < a.radius) & (n > 0)
           & (np.abs(m146 - t146) < a.ref_dmag) & (np.abs(m2 - t2) < a.ref_dmag))
    cal = (good & (np.abs(col - tcol) < a.cal_dcol)
           & (np.abs(m146 - a.cal_mag) < a.cal_dmag) & (d < a.cal_radius))

    nsim = sim.sum() - 1
    print(f"PSF stars ({MASTER} {mlo:.2f} to {mhi:.2f} = target -{t146 - mlo:.2f}/+{a.dmag_faint}"
          f"{' (saturation limit)' if mlo == a.mag_limit else ''}, |dcol|<{a.dcol}, d<{a.radius:g}, "
          f"no neighbor within {a.isolation:g} pix): {nsim}"
          f" ({crowded.sum()} rejected for a neighbor)"
          f"   reference stars: {ref.sum()}   calibration stars: {cal.sum()}")
    if not 20 <= nsim <= 40:
        print(f"cmd_diagram: WARNING {nsim} PSF stars; MORIA wants 20-40 "
              "(change --dmag-bright/--dmag-faint/--dcol/--radius)")

    # ---- output lists (MORIA formats)
    isim = np.flatnonzero(sim)
    upsf = np.ones(len(isim), dtype=int)
    upsf[0] = 0                           # the target is not a PSF star
    np.savetxt("NEARBY_SIM_STARS.XYIVB_targ",
               np.column_stack([x[isim], y[isim], m146[isim], m2[isim], upsf]),
               fmt="%10.3f %10.3f %8.4f %8.4f %1d",
               header="xu         yu      miu      mvu   upsf \n"
                      f"miu = {MASTER}, mvu = {f2} (instrumental); first line = target")
    np.savetxt("NEARBY_REF_STARS.XYIVB_targ",
               np.column_stack([x[ref], y[ref], m146[ref], m2[ref]]),
               fmt="%10.3f %10.3f %8.4f %8.4f",
               header="xuref      yuref   miuref      mvuref \n"
                      f"miuref = {MASTER}, mvuref = {f2} (instrumental)")
    np.savetxt("NOTFAR_CAL_STARS.XYIVB_targ",
               np.column_stack([x[cal], y[cal], m146[cal], m2[cal],
                                np.ones(cal.sum(), dtype=int), n[cal] + 1]),
               fmt="%10.3f %10.3f %8.4f %8.4f %1d %6d",
               header=" #  xuref      yuref    miuref   mvuref  upsf iMuref  \n"
                      f"miuref = {MASTER}, mvuref = {f2} (instrumental); "
                      "iMuref = line in the MATCHUP files")
    with open("NEARBY_SIM_STARS.reg", "w") as f:
        f.write("# Region file format: DS9 version 4.1\nphysical\n")
        f.write(f"point({x[0]:.3f},{y[0]:.3f}) # point=x 12 color=red "
                f"text={{target}}\n")
        for k in isim[1:]:
            f.write(f"circle({x[k]:.3f},{y[k]:.3f},3) # color=magenta "
                    f"text={{{ids[k]}}}\n")
    print("wrote NEARBY_SIM_STARS.XYIVB_targ NEARBY_REF_STARS.XYIVB_targ "
          "NOTFAR_CAL_STARS.XYIVB_targ NEARBY_SIM_STARS.reg")

    # ---- plotting styles: every star a small black x, a thin royal-blue box
    # around the selected stars, a crimson box around the PSF candidates
    # rejected for a neighbor, a larger open green box on the target
    def stars(ax, xs, ys, label="all stars"):
        ax.scatter(xs, ys, marker="x", s=12, lw=0.7, c="k", label=label, zorder=2,
                   rasterized=True)

    # the region shown in the position panels: the selection circle and a
    # bit more, but no more than the whole field
    def zoom(ax, r):
        h = 1.15 * r
        xs, ys = x[m146 != 0], y[m146 != 0]
        ax.set_xlim(max(x[0] - h, xs.min() - 5), min(x[0] + h, xs.max() + 5))
        ax.set_ylim(max(y[0] - h, ys.min() - 5), min(y[0] + h, ys.max() + 5))

    def near(r):
        return (m146 != 0) & (np.abs(x - x[0]) < 1.2 * r) & (np.abs(y - y[0]) < 1.2 * r)

    def boxes(ax, xs, ys, label):
        ax.scatter(xs, ys, marker="s", s=70, lw=0.7, facecolors="none",
                   edgecolors="royalblue", label=label, zorder=3.5)  # over the rejected

    def rejected(ax, xs, ys):
        if len(xs):
            ax.scatter(xs, ys, marker="s", s=70, lw=0.9, facecolors="none",
                       edgecolors="crimson", zorder=3,
                       label=f"rejected: neighbor < {a.isolation:g} pix ({len(xs)})")

    def target(ax, xt, yt):
        ax.scatter(xt, yt, marker="s", s=110, lw=1.5, facecolors="none",
                   edgecolors="limegreen", label="target", zorder=5)

    # ---- show_cmd_targ.pdf
    fig, ax = plt.subplots(2, 2, figsize=(11, 10))
    ylim = (np.max(m146[good]) + 0.3, np.min(m146[good]) - 0.3)
    psf = sim & (n > 0)

    a1 = ax[0, 0]
    stars(a1, col[good], m146[good])
    boxes(a1, col[psf], m146[psf], f"PSF stars ({nsim})")
    rejected(a1, col[crowded], m146[crowded])
    target(a1, tcol, t146)
    a1.add_patch(plt.Rectangle((tcol - a.dcol, mlo), 2 * a.dcol,
                               mhi - mlo, fill=False, ec="purple", ls="--", zorder=4))
    a1.set_ylim(*ylim)
    a1.set_xlabel(clab)
    a1.set_ylabel(f"{MASTER} (instrumental)")
    a1.set_title("CMD (selection)")
    a1.legend(loc="lower left", fontsize=9, frameon=True, framealpha=0.9)

    a2 = ax[0, 1]
    if f3:
        both = good3 & good
        stars(a2, col3[good3], m146[good3])
        boxes(a2, col3[psf & both], m146[psf & both], f"PSF stars with {f3}")
        if good3[0]:
            target(a2, col3[0], t146)
        a2.set_ylim(*ylim)
        a2.set_xlabel(clab3)
        a2.set_ylabel(f"{MASTER} (instrumental)")
        a2.set_title("CMD (not used in the selection)")
        a2.legend(loc="lower left", fontsize=9, frameon=True, framealpha=0.9)
    else:
        a2.text(0.5, 0.5, f"no third filter\n(only {MASTER} and {f2})",
                ha="center", va="center", transform=a2.transAxes)
        a2.set_axis_off()

    a3 = ax[1, 0]
    stars(a3, x[near(a.radius)], y[near(a.radius)])
    a3.scatter(x[ref], y[ref], s=60, facecolors="none", edgecolors="teal",
               label=f"reference stars ({ref.sum()})", zorder=3)
    boxes(a3, x[psf], y[psf], "PSF stars")
    rejected(a3, x[crowded], y[crowded])
    target(a3, x[0], y[0])
    a3.add_patch(plt.Circle((x[0], y[0]), a.radius, color="hotpink", fill=False, lw=1.5))
    zoom(a3, a.radius)
    a3.set_aspect("equal")
    a3.set_xlabel("x (F146 master frame)")
    a3.set_ylabel("y")
    a3.set_title("positions")
    a3.legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.9)

    a4 = ax[1, 1]
    if STACK.is_file():
        img = fits.getdata(STACK)
        hdr = fits.getheader(STACK)
        ltv1, ltv2 = hdr.get("LTV1", 0.0), hdr.get("LTV2", 0.0)
        # image pixel (1-based) = master coordinate + LTV; only the region
        # around the target is drawn (the stack can be the whole chip)
        h = 1.2 * a.radius
        ny, nx = img.shape
        i0 = int(max(np.floor(x[0] + ltv1 - h), 1))
        i1 = int(min(np.ceil(x[0] + ltv1 + h), nx))
        j0 = int(max(np.floor(y[0] + ltv2 - h), 1))
        j1 = int(min(np.ceil(y[0] + ltv2 + h), ny))
        img = img[j0 - 1:j1, i0 - 1:i1]
        ext = (i0 - 0.5 - ltv1, i1 + 0.5 - ltv1, j0 - 0.5 - ltv2, j1 + 0.5 - ltv2)
        norm = ImageNormalize(img[np.isfinite(img)], interval=PercentileInterval(99.5),
                              stretch=AsinhStretch(0.05))
        a4.imshow(img, origin="lower", extent=ext, cmap="gray_r", norm=norm)
        boxes(a4, x[psf], y[psf], "PSF stars")
        rejected(a4, x[crowded], y[crowded])
        target(a4, x[0], y[0])
        zoom(a4, a.radius)
        a4.set_title(f"PSF stars on {STACK}", fontsize=9)
        a4.set_xlabel("x (F146 master frame)")
        a4.set_ylabel("y")
    else:
        a4.text(0.5, 0.5, f"{STACK} not found", ha="center", transform=a4.transAxes)
        a4.set_axis_off()

    fig.suptitle(f"target {ids[0]}: {MASTER} {t146:.3f}, {clab} {tcol:.3f}   "
                 f"(PSF stars {MASTER} {mlo:.2f} to {mhi:.2f}, |dcol|<{a.dcol})")
    fig.tight_layout()
    fig.savefig("show_cmd_targ.pdf")
    plt.close(fig)

    # ---- show_cmd_Cal.pdf
    fig, ax = plt.subplots(1, 2, figsize=(11, 5))
    stars(ax[0], col[good], m146[good])
    boxes(ax[0], col[cal], m146[cal], f"calibration stars ({cal.sum()})")
    target(ax[0], tcol, t146)
    ax[0].add_patch(plt.Rectangle((tcol - a.cal_dcol, a.cal_mag - a.cal_dmag),
                                  2 * a.cal_dcol, 2 * a.cal_dmag, fill=False,
                                  ec="purple", ls="--", zorder=4))
    ax[0].set_ylim(*ylim)
    ax[0].set_xlabel(clab)
    ax[0].set_ylabel(f"{MASTER} (instrumental)")
    ax[0].set_title("CMD")
    ax[0].legend(loc="lower left", fontsize=9, frameon=True, framealpha=0.9)
    stars(ax[1], x[near(a.cal_radius)], y[near(a.cal_radius)])
    boxes(ax[1], x[cal], y[cal], "calibration stars")
    target(ax[1], x[0], y[0])
    ax[1].add_patch(plt.Circle((x[0], y[0]), a.cal_radius, color="hotpink",
                               fill=False, lw=1.5))
    zoom(ax[1], a.cal_radius)
    ax[1].set_aspect("equal")
    ax[1].set_xlabel("x (F146 master frame)")
    ax[1].set_ylabel("y")
    ax[1].set_title("calibration stars")
    ax[1].legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.9)
    fig.tight_layout()
    fig.savefig("show_cmd_Cal.pdf")
    plt.close(fig)
    print("wrote show_cmd_targ.pdf show_cmd_Cal.pdf")


if __name__ == "__main__":
    main()
