#!/usr/bin/env python
"""
The xym2mat magnitude window for pass 2 of a second filter (run_all.src).

Pass 2 matches the catalogs of this filter to the master list of another
filter.  The pass-1 window ("m-13.5,-10") picks the brightest stars of this
filter, but the brightest stars of a redder filter are the ones that are
saturated -- and so missing -- in the master filter (e.g. F213 brighter
than ~-10.3 is F146 brighter than ~-11.8, where the F146 catalogs stop).
Then xym2mat has (almost) no stars in common with the master and fails.

This matches MATCHUP.XYM.01 (pass 1 of this filter) to the master list,
measures the frame offset and the instrumental zero point
ZP = m_master - m_this, and prints the window for this filter's catalogs
that covers the same stars as the master's own window:

    bright end: the brightest master star + MARGIN, minus ZP
    faint end:  MFAINT (the master's pass-1 faint limit) minus ZP, or
                fainter if that holds fewer than NMIN stars of the catalog

usage: python master_window.py MASTER MATCHUP.XYM.01 CATALOG [MFAINT]
    prints "lo hi" on stdout, the diagnostics on stderr; exit status 1 if
    the two lists cannot be matched
"""
import sys

import numpy as np
from scipy.spatial import cKDTree

MARGIN = 0.25     # mag below the master's brightest star (near saturation)
NMIN = 200        # at least this many catalog stars in the window
NBRIGHT = 15000   # stars of each list used to find the frame offset
RSEARCH = 100     # pix, largest frame offset searched for
RMATCH = 1.0      # pix, match radius once the offset is known


def read(path, cols=(0, 1, 2)):
    a = np.loadtxt(path, usecols=cols, comments="#", ndmin=2)
    return a[(a[:, 2] != 0) & (a[:, 0] > -2000)]   # mag 0 / x -2500: not measured


def log(msg):
    print(f"master_window.py: {msg}", file=sys.stderr)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    master, this, cat = (read(p) for p in sys.argv[1:4])
    mfaint = float(sys.argv[4]) if len(sys.argv) > 4 else -10.0

    # frame offset: 2-D histogram of the separations of the brightest stars
    mb = master[np.argsort(master[:, 2])[:NBRIGHT]]
    tb = this[np.argsort(this[:, 2])[:NBRIGHT]]
    tree = cKDTree(mb[:, :2])
    pairs = tree.query_ball_point(tb[:, :2], r=RSEARCH)
    dx = np.concatenate([mb[p, 0] - x for p, x in zip(pairs, tb[:, 0])])
    dy = np.concatenate([mb[p, 1] - y for p, y in zip(pairs, tb[:, 1])])
    nb = 2 * RSEARCH
    h, xe, ye = np.histogram2d(dx, dy, bins=nb, range=[[-RSEARCH, RSEARCH]] * 2)
    i, j = np.unravel_index(h.argmax(), h.shape)
    if h.max() < 10 * max(h.mean(), 1):
        log(f"no clear offset between the lists (peak {h.max():.0f}, mean {h.mean():.1f})")
        sys.exit(1)
    ox, oy = (xe[i] + xe[i + 1]) / 2, (ye[j] + ye[j + 1]) / 2

    # refine with every star, then the zero point
    tree = cKDTree(master[:, :2])
    for r in (2 * RMATCH, RMATCH):
        d, k = tree.query(this[:, :2] + [ox, oy], distance_upper_bound=r)
        ok = np.isfinite(d)
        ox += np.median(master[k[ok], 0] - this[ok, 0] - ox)
        oy += np.median(master[k[ok], 1] - this[ok, 1] - oy)
    if ok.sum() < 50:
        log(f"only {ok.sum()} stars matched within {RMATCH} pix")
        sys.exit(1)
    zp = np.median(master[k[ok], 2] - this[ok, 2])
    log(f"{ok.sum()} of {len(this)} stars matched to the master; frame offset "
        f"dx {ox:+.2f} dy {oy:+.2f} pix; ZP (master - this) {zp:+.3f}")
    if max(abs(ox), abs(oy)) > 3:
        log("WARNING the frames differ by more than 3 pix: xym2mat pass 2 "
            "starts from the pass-1 MAT files and may not find the match")

    lo = master[:, 2].min() + MARGIN - zp
    hi = mfaint - zp
    m = np.sort(cat[cat[:, 2] >= lo, 2])
    if len(m) < NMIN:
        log(f"only {len(m)} catalog stars fainter than {lo:.2f}")
        sys.exit(1)
    hi = max(hi, m[NMIN - 1] + 0.01)
    n = np.sum((cat[:, 2] >= lo) & (cat[:, 2] <= hi))
    log(f"master brightest {master[:, 2].min():.2f} (saturation); window for "
        f"this filter m{lo:.2f},{hi:.2f} = master {lo + zp:.2f}..{hi + zp:.2f} "
        f"({n} stars of {sys.argv[3]})")
    print(f"{lo:.2f} {hi:.2f}")


if __name__ == "__main__":
    main()
