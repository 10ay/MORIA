#!/usr/bin/env python
"""
Position contours of the 06.FIT MCMC on the supersampled image of the fit
(Roman version of the HST 1star-contour_HST.py).

Run it in a fit directory (06.FIT/<F>/1star-fit or 2star-fit) after
run_mcmc_expand_average.src:

    python ../../../scripts/06.FIT/plot_position_contours.py
    python ../../../scripts/06.FIT/plot_position_contours.py --burn 50000 --half both --zoom 8

Inputs (found in the current directory):
    uvp2tri_scon_fsky_<tag>.06.pix_show.fits   the supersampled image
    expanded_mcmc.txt                          the expanded MCMC chain

pix_show is 4001 x 2001 at 0.01 pix per sample, the offset (du, dv) from
the target's reference position running from -10 to +10 pix.  Each sample
is the mean of the pixels of all exposures whose center is within 0.5 pix
of it.  Left half: data - sky - model (the residual); right half:
data - sky.  The x1, y1 (x2, y2, x3, y3) of the chain are in the same
(du, dv) pix, so they go straight on top -- no PNG, no pixel offsets to
work out by hand as with the HST version.

The contours enclose 68.3, 95.5 and 99.7% of the chain after the burn-in
(a 2-D histogram, lightly smoothed).  For each image half the plot has two
panels: the star (+-ZOOM pix, default 6) with the contours and the best
fit, and a close-up of the contours (+-ZOOMC pix, default 0.5; the green
box in the star panel) over the same image.  A 2- or 3-star fit gets the contours of every star
whose position moved in the chain.

Output: <tag>_position_contours.pdf and .png (or --out NAME.pdf).
"""
import argparse
import glob
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter

try:
    import smplotlib  # noqa: F401  (S. Terry's preferred plotting style)
except ImportError:
    pass

CONF = (0.683, 0.955, 0.997)
STEP = 0.01          # pix per pix_show sample
HALF = 1000          # pix_show index of offset 0 (0-based), each half
COLORS = ("deepskyblue", "orange", "magenta")


def read_chain(path, burn):
    """x1 y1 x2 y2 x3 y3 of expanded_mcmc.txt after the burn-in."""
    c = np.loadtxt(path, comments="#", usecols=range(6))
    if burn < 1:
        burn = int(burn * len(c))
    if burn >= len(c):
        sys.exit(f"plot_position_contours.py: burn-in {burn} >= {len(c)} steps")
    return c[int(burn):]


def levels(h, conf):
    """density levels of the histogram h enclosing the fractions conf."""
    v = np.sort(h.ravel())[::-1]
    cum = np.cumsum(v) / v.sum()
    return sorted(v[min(np.searchsorted(cum, f), len(v) - 1)] for f in conf)


def contour(ax, x, y, color, label):
    sx, sy = x.std(), y.std()
    s = max(sx, sy, 1e-4)
    rng = [[x.mean() - 6 * s, x.mean() + 6 * s], [y.mean() - 6 * s, y.mean() + 6 * s]]
    h, xe, ye = np.histogram2d(x, y, bins=80, range=rng)
    h = gaussian_filter(h, 1.2)
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    ax.contour(xc, yc, h.T, levels=levels(h, CONF), colors=color,
               linewidths=(1.6, 1.2, 0.8))
    ax.plot(np.median(x), np.median(y), "+", color=color, ms=10, mew=1.5,
            label=f"{label}: ({np.median(x):+.4f} $\\pm$ {sx:.4f}, "
                  f"{np.median(y):+.4f} $\\pm$ {sy:.4f})")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--chain", default="expanded_mcmc.txt")
    p.add_argument("--image", help="pix_show file (default: the *.06.pix_show.fits here)")
    p.add_argument("--burn", type=float, default=50000,
                   help="burn-in: steps (>=1) or fraction (<1) of the chain "
                        "(default 50000, the NSKIP of run_mcmc_expand_average.src)")
    p.add_argument("--half", choices=("data", "residual", "both"), default="both",
                   help="which half of pix_show: data - sky, the residual, or both")
    p.add_argument("--zoom", type=float, default=6.0,
                   help="half-width of the star panels, pix (default 6; "
                        "pix_show goes to 10)")
    p.add_argument("--zoomc", type=float, default=0.5,
                   help="half-width of the contour close-ups, pix (default 0.5; "
                        "at least 3 sigma of the chain)")
    p.add_argument("--vmin", type=float, default=None, help="color scale minimum")
    p.add_argument("--vmax", type=float, default=None, help="color scale maximum")
    p.add_argument("--out", default=None, help="output file (.pdf; a .png is made too)")
    a = p.parse_args()

    image = a.image or (sorted(glob.glob("*.06.pix_show.fits")) or [None])[0]
    if not image:
        sys.exit("plot_position_contours.py: no *.06.pix_show.fits here (give --image)")
    tag = image.split(".06.pix_show")[0].replace("uvp2tri_scon_fsky_", "")
    pix = fits.getdata(image).astype(float)            # (2001 rows, 4001 cols)
    halves = {"residual": pix[:, 0:2001], "data": pix[:, 2000:4001]}
    use = ["data", "residual"] if a.half == "both" else [a.half]

    c = read_chain(a.chain, a.burn)
    stars = [(c[:, 2 * k], c[:, 2 * k + 1]) for k in range(3)]
    stars = [(k, x, y) for k, (x, y) in enumerate(stars)
             if k == 0 or (np.ptp(x) > 0 or np.ptp(y) > 0)]
    s_all = max(max(x.std(), y.std()) for _, x, y in stars)
    zoomc = max(a.zoomc, 3 * s_all)
    xm, ym = np.median(stars[0][1]), np.median(stars[0][2])
    print(f"plot_position_contours.py: {image}, {len(c)} chain steps after the "
          f"burn-in, {len(stars)} star(s)")
    for k, x, y in stars:
        print(f"  star {k + 1}: x {np.median(x):+.4f} +- {x.std():.4f}  "
              f"y {np.median(y):+.4f} +- {y.std():.4f} pix")

    ext = (-HALF * STEP - STEP / 2, HALF * STEP + STEP / 2) * 2
    fig, ax = plt.subplots(len(use), 2, figsize=(13, 6.3 * len(use)), squeeze=False)
    for row, name in enumerate(use):
        img = halves[name]
        near = img[HALF - int(a.zoom / STEP):HALF + int(a.zoom / STEP) + 1,
                   HALF - int(a.zoom / STEP):HALF + int(a.zoom / STEP) + 1]
        if name == "data":
            vmin = a.vmin if a.vmin is not None else -0.02 * np.nanmax(near)
            vmax = a.vmax if a.vmax is not None else np.nanmax(near)
            cmap = "gray_r"
            title = "data $-$ sky"
        else:
            w = np.nanmax(np.abs(near))
            vmin = a.vmin if a.vmin is not None else -w
            vmax = a.vmax if a.vmax is not None else w
            cmap = "RdBu_r"
            title = "data $-$ sky $-$ model (residual)"
        for col, half_width in enumerate((a.zoom, zoomc)):
            axx = ax[row, col]
            cx, cy = (0.0, 0.0) if col == 0 else (xm, ym)
            lo, hi = vmin, vmax
            if col == 1 and a.vmin is None and a.vmax is None:
                # the close-up on its own color range (it is only a few
                # samples across), else it is one flat color
                i0 = int(round(HALF + (cx - half_width) / STEP))
                i1 = int(round(HALF + (cx + half_width) / STEP)) + 1
                j0 = int(round(HALF + (cy - half_width) / STEP))
                j1 = int(round(HALF + (cy + half_width) / STEP)) + 1
                box = img[max(j0, 0):j1, max(i0, 0):i1]
                lo, hi = np.nanmin(box), np.nanmax(box)
                if hi <= lo:
                    lo, hi = lo - 1, hi + 1
            # a diverging map only where its middle is 0 (not in the close-up
            # of the residual, which is all one sign)
            cm = cmap if (col == 0 or cmap == "gray_r") else "viridis"
            im = axx.imshow(img, origin="lower", extent=ext, cmap=cm, vmin=lo,
                            vmax=hi, interpolation="nearest")
            fig.colorbar(im, ax=axx, fraction=0.046, pad=0.03,
                         label="DN/s (mean over the exposures)")
            for k, x, y in stars:
                contour(axx, x, y, COLORS[k], f"star {k + 1}")
            if col == 0:
                axx.add_patch(plt.Rectangle((xm - zoomc, ym - zoomc), 2 * zoomc,
                                            2 * zoomc, fill=False, ec="green", lw=0.8))
            axx.set_xlim(cx - half_width, cx + half_width)
            axx.set_ylim(cy - half_width, cy + half_width)
            axx.set_aspect("equal")
            axx.set_xlabel("du (pix)")
            axx.set_ylabel("dv (pix)")
            axx.set_title(f"{tag}: {title}" + ("" if col == 0 else ", close-up"),
                          fontsize=11)
        ax[row, 0].legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.9)
    fig.text(0.5, 0.005, "contours: 68.3, 95.5, 99.7% of the MCMC positions; "
             "image: pix_show (0.01 pix samples, offsets from the reference position)",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    out = a.out or f"{tag}_position_contours.pdf"
    fig.savefig(out)
    fig.savefig(out.rsplit(".", 1)[0] + ".png", dpi=110)
    print(f"  wrote {out} and {out.rsplit('.', 1)[0]}.png")


if __name__ == "__main__":
    main()
