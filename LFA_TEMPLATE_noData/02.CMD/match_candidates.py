#!/usr/bin/env python
"""
Find the stars of an external RA/Dec list in the MATCHUP files of this
directory and make image cutouts around each one, to check the matches.

The list is a CSV with (at least) RA and Dec columns in degrees.  Each star
is matched to the nearest MATCHUP star, using the RA/Dec of columns 18-19 of
MATCHUP.F146.XYM.02 (matchup_radec.py, 01.XYM).  A match counts if it is
within --max-sep mas (default 100, ~1 pix); otherwise the star is "no match"
(fainter than the MATCHUP limit, or blended with a brighter star) and the
nearest MATCHUP star is only listed.

Second check: if the CSV has a calibrated F146 magnitude (--cal-mag, default
column f146_lc_mag), the zero point cal - F146(instrumental) is the median
over the matches; a match that is more than --zp-tol mag (default 0.3) off
it is flagged "check" (another star, a blend, or a variable at another
phase).

Outputs (<stem> = name of the CSV without .csv):
    <stem>_matched.csv     the CSV columns, then match (1/0), nid (MATCHUP
                           N-ID of the nearest star), row (its star line,
                           0-indexed), x, y (master frame), sep_mas,
                           nn2_mas (the next-nearest MATCHUP star),
                           m146, m213, m087 (0 = not measured), dmag (cal -
                           m146 - ZP), flag.  plot_cmds.py --mark reads it.
    <stem>_cutouts.pdf     one page per star: the F146, F213 and F087
                           stacks (../01.XYM/<F>/outputq.fits) around it.
                           Red cross = the CSV RA/Dec; green circle = the
                           matched MATCHUP star (gray dashed if no match);
                           small gray circles = the other MATCHUP stars.
                           Detector orientation (as DS9 shows outputq.fits),
                           with the N and E arrows.

usage:
    python match_candidates.py m13_sca02_candidates_radec.csv
    python match_candidates.py list.csv --half-size 40 --max-sep 150
"""
import argparse
import csv
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from astropy.io import fits
from astropy.visualization import AsinhStretch, ImageNormalize, PercentileInterval
from astropy.wcs import WCS, FITSFixedWarning
from scipy.spatial import cKDTree

import smplotlib

FILTERS = ("F146", "F213", "F087")
MASTER = "F146"


def read_matchup(f):
    """x, y, mag, N-ID, RA, Dec of every star line of MATCHUP.<f>.XYM.02"""
    x, y, m, ids, ra, dec = [], [], [], [], [], []
    for line in open(f"MATCHUP.{f}.XYM.02"):
        if line.startswith("#") or not line.strip():
            continue
        c = line.split("#")[0].split()
        x.append(float(c[0]))
        y.append(float(c[1]))
        m.append(float(c[2]))
        ids.append(c[11])
        if len(c) >= 19:
            ra.append(float(c[17]))
            dec.append(float(c[18]))
    if f == MASTER and len(ra) != len(x):
        sys.exit(f"match_candidates.py: MATCHUP.{f}.XYM.02 has no RA/Dec "
                 f"(columns 18-19); run matchup_radec.py in 01.XYM first")
    return (np.array(x), np.array(y), np.array(m), np.array(ids),
            np.array(ra), np.array(dec))


def column(names, want, label):
    for n in names:
        if n.strip().lower() == want.lower():
            return n
    sys.exit(f"match_candidates.py: no {label} column '{want}' in the CSV "
             f"(columns: {', '.join(names)})")


def load_stack(f):
    path = Path(f"../01.XYM/{f}/outputq.fits")
    if not path.is_file():
        print(f"match_candidates.py: no {path}; no {f} cutouts")
        return None
    with fits.open(path) as h:
        img = h[0].data.astype(np.float32)
        hd = h[0].header
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        w = WCS(hd)
    # image pixel = master (MATCHUP) position + LTV
    return img, w, hd.get("LTV1", 0.0), hd.get("LTV2", 0.0)


def compass(ax, w, xc, yc, ltv, length):
    """N and E arrows at the lower left of the cutout"""
    ra0, de0 = w.all_pix2world(xc + ltv[0], yc + ltv[1], 1)
    step = 1.0 / 3600
    xn, yn = w.all_world2pix(ra0, de0 + step, 1)
    xe, ye = w.all_world2pix(ra0 + step / np.cos(np.radians(de0)), de0, 1)
    x0, y0 = xc - 0.7 * length, yc - 0.7 * length
    for (xx, yy), lab in (((xn, yn), "N"), ((xe, ye), "E")):
        d = np.array([xx - ltv[0] - xc, yy - ltv[1] - yc])
        d = d / np.hypot(*d) * 0.25 * length
        ax.annotate("", xy=(x0 + d[0], y0 + d[1]), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="->", color="yellow", lw=1.2))
        ax.text(x0 + 1.35 * d[0], y0 + 1.35 * d[1], lab, color="yellow",
                ha="center", va="center", fontsize=9)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", help="CSV with the RA/Dec of the stars")
    p.add_argument("--ra-col", default="ra", help="RA column, deg (default ra)")
    p.add_argument("--dec-col", default="dec", help="Dec column, deg (default dec)")
    p.add_argument("--id-col", default="star_id", help="ID column (default star_id)")
    p.add_argument("--label-col", default="label",
                   help="label column, shown on the cutouts (default label)")
    p.add_argument("--cal-mag", default="f146_lc_mag",
                   help="calibrated F146 mag column for the zero-point check "
                        "(default f146_lc_mag; skipped if it is not there)")
    p.add_argument("--max-sep", type=float, default=100.0,
                   help="largest separation of a match, mas (default 100)")
    p.add_argument("--zp-tol", type=float, default=0.3,
                   help="flag a match more than this many mag off the zero "
                        "point (default 0.3)")
    p.add_argument("--half-size", type=int, default=30,
                   help="cutout half-size, pix (default 30 = 3.2\")")
    a = p.parse_args()

    rows = list(csv.DictReader(open(a.csv)))
    names = list(rows[0].keys())
    rcol = column(names, a.ra_col, "RA")
    dcol = column(names, a.dec_col, "Dec")
    icol = next((n for n in names if n.lower() == a.id_col.lower()), None)
    lcol = next((n for n in names if n.lower() == a.label_col.lower()), None)
    ccol = next((n for n in names if n.lower() == a.cal_mag.lower()), None)
    cra = np.array([float(r[rcol]) for r in rows])
    cdec = np.array([float(r[dcol]) for r in rows])
    cid = [r[icol] if icol else str(i + 1) for i, r in enumerate(rows)]
    clab = [r[lcol] if lcol else "" for r in rows]

    cat = {f: read_matchup(f) for f in FILTERS if Path(f"MATCHUP.{f}.XYM.02").is_file()}
    if MASTER not in cat:
        sys.exit(f"match_candidates.py: no MATCHUP.{MASTER}.XYM.02 here")
    x, y, _, ids, ra, dec = cat[MASTER]
    for f in cat:
        if not np.array_equal(cat[f][3], ids):
            sys.exit(f"match_candidates.py: MATCHUP.{f}.XYM.02 does not have the "
                     f"stars of MATCHUP.{MASTER}.XYM.02 in the same order")
    mags = {f: (cat[f][2] if f in cat else np.zeros(len(x))) for f in FILTERS}

    # tangent-plane offsets in mas around the middle of the list
    ra0, de0 = np.median(cra), np.median(cdec)
    cosd = np.cos(np.radians(de0))
    plane = lambda r, d: np.column_stack([((r - ra0 + 180) % 360 - 180) * cosd * 3.6e6,
                                          (d - de0) * 3.6e6])
    sep, k = cKDTree(plane(ra, dec)).query(plane(cra, cdec), k=2)
    nn, sep, nn2 = k[:, 0], sep[:, 0], sep[:, 1]
    match = sep <= a.max_sep

    off = plane(ra[nn[match]], dec[nn[match]]) - plane(cra[match], cdec[match])
    if match.any():
        print(f"match_candidates.py: {match.sum()} of {len(rows)} matched within "
              f"{a.max_sep:g} mas; median offset MATCHUP - CSV: RA "
              f"{np.median(off[:, 0]):+.0f}, Dec {np.median(off[:, 1]):+.0f} mas")

    # zero point from the calibrated mags of the matches
    dmag = np.full(len(rows), np.nan)
    if ccol:
        cal = np.array([float(r[ccol]) for r in rows])
        ok = match & (mags[MASTER][nn] != 0)
        if ok.sum():
            zp = np.median(cal[ok] - mags[MASTER][nn[ok]])
            dmag = np.where(mags[MASTER][nn] != 0, cal - mags[MASTER][nn] - zp, np.nan)
            print(f"match_candidates.py: zero point {ccol} - {MASTER} = {zp:.3f} "
                  f"(median of {ok.sum()} matches)")

    used = {}
    for i in np.flatnonzero(match):
        used.setdefault(nn[i], []).append(cid[i])
    flags = []
    for i in range(len(rows)):
        if not match[i]:
            flags.append("no match")
        elif len(used[nn[i]]) > 1:
            flags.append("shared:" + "+".join(used[nn[i]]))
        elif np.isfinite(dmag[i]) and abs(dmag[i]) > a.zp_tol:
            flags.append("check dmag")
        else:
            flags.append("ok")

    print(f"\n{'id':>8} {'label':16} {'N-ID':8} {'sep':>6} {'nn2':>6} "
          f"{'x':>8} {'y':>8} {'F146':>7} {'F213':>7} {'F087':>7} {'dmag':>6}  flag")
    for i in range(len(rows)):
        j = nn[i]
        print(f"{cid[i]:>8} {clab[i][:16]:16} {ids[j]:8} {sep[i]:6.0f} {nn2[i]:6.0f} "
              f"{x[j]:8.2f} {y[j]:8.2f} " +
              " ".join(f"{mags[f][j]:7.3f}" for f in FILTERS) +
              f" {dmag[i]:+6.2f}  {flags[i]}".replace("+  nan", "   nan"))
    print("(sep, nn2 = distance to the nearest and next-nearest MATCHUP star, mas;"
          " 1 pix = 108 mas)")

    stem = Path(a.csv).stem
    out = f"{stem}_matched.csv"
    with open(out, "w", newline="") as fo:
        wr = csv.writer(fo)
        wr.writerow(names + ["match", "nid", "row", "x", "y", "sep_mas", "nn2_mas",
                             "m146", "m213", "m087", "dmag", "flag"])
        for i, r in enumerate(rows):
            j = nn[i]
            wr.writerow([r[n] for n in names] +
                        [int(match[i]), ids[j], j, f"{x[j]:.3f}", f"{y[j]:.3f}",
                         f"{sep[i]:.1f}", f"{nn2[i]:.1f}"] +
                        [f"{mags[f][j]:.4f}" for f in FILTERS] +
                        ["" if np.isnan(dmag[i]) else f"{dmag[i]:.3f}", flags[i]])
    print(f"\nmatch_candidates.py: {out}")

    # cutouts
    stacks = {f: load_stack(f) for f in FILTERS}
    h = a.half_size
    tree = cKDTree(np.column_stack([x, y]))
    pdf_name = f"{stem}_cutouts.pdf"
    with PdfPages(pdf_name) as pdf:
        for i in range(len(rows)):
            fig, axs = plt.subplots(1, 3, figsize=(13, 4.9))
            # center: the CSV position in the master frame (from the F146 stack WCS)
            st = stacks[MASTER] or next(s for s in stacks.values() if s)
            img, w, l1, l2 = st
            px, py = w.all_world2pix(cra[i], cdec[i], 1)
            xc, yc = float(px) - l1, float(py) - l2
            near = tree.query_ball_point([xc, yc], 1.45 * h)
            for ax, f in zip(axs, FILTERS):
                ax.set_title(f)
                ax.set_xlabel("x (master frame)")
                if stacks[f] is None:
                    ax.text(0.5, 0.5, "no stack", transform=ax.transAxes, ha="center")
                    continue
                img, w, l1, l2 = stacks[f]
                # outputq.fits pixel (1-indexed) = master + LTV
                i0 = int(round(xc + l1)) - h - 1
                j0 = int(round(yc + l2)) - h - 1
                ii0, jj0 = max(i0, 0), max(j0, 0)
                cut = img[jj0:j0 + 2 * h + 1, ii0:i0 + 2 * h + 1]
                ext = (ii0 + 1 - l1 - 0.5, ii0 + cut.shape[1] + 1 - l1 - 0.5,
                       jj0 + 1 - l2 - 0.5, jj0 + cut.shape[0] + 1 - l2 - 0.5)
                good = cut[np.isfinite(cut)]
                if good.size:
                    norm = ImageNormalize(good, interval=PercentileInterval(99.7),
                                          stretch=AsinhStretch(0.05))
                    ax.imshow(cut, origin="lower", cmap="gray", norm=norm, extent=ext)
                for k2 in near:
                    if k2 != nn[i] and mags[f][k2] != 0:
                        ax.add_patch(plt.Circle((x[k2], y[k2]), 2.0, fill=False,
                                                color="0.6", lw=0.6))
                if mags[f][nn[i]] != 0 or f == MASTER:
                    ax.add_patch(plt.Circle((x[nn[i]], y[nn[i]]), 3.0, fill=False,
                                            color="lime" if match[i] else "0.8",
                                            ls="-" if match[i] else "--", lw=1.4))
                ax.plot(xc, yc, "+", color="red", ms=14, mew=1.4)
                ax.set_xlim(xc - h, xc + h)
                ax.set_ylim(yc - h, yc + h)
                ax.ticklabel_format(useOffset=False, style="plain")
                compass(ax, w, xc, yc, (l1, l2), h)
                m = mags[f][nn[i]]
                ax.text(0.03, 0.97, f"{ids[nn[i]]}  {m:.2f}" if m != 0 else
                        f"{ids[nn[i]]}  not measured", transform=ax.transAxes,
                        va="top", color="yellow", fontsize=9)
            axs[0].set_ylabel("y (master frame)")
            fig.suptitle(f"{cid[i]}  {clab[i]}   RA {cra[i]:.6f}  Dec {cdec[i]:+.6f}   "
                         f"sep {sep[i]:.0f} mas   {flags[i]}", fontsize=12)
            fig.tight_layout()
            pdf.savefig(fig, dpi=150)
            plt.close(fig)
    print(f"match_candidates.py: {pdf_name} ({len(rows)} pages)")


if __name__ == "__main__":
    main()
