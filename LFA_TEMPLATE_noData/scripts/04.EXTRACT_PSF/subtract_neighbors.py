#!/usr/bin/env python
"""
EXTRACT_PSF step 0b: take the light of the neighboring stars out of the
pixels around the PSF stars before uvp2psf builds the PSF.

In these crowded fields the pixels a few pix from a PSF star are a mix of a
little light of the star and a lot of light of its neighbors.  uvp2psf
takes a clipped mean of them at each point of the PSF grid, and with that
many neighbors it comes out too low: the PSF lost its wings (negative at
3-7 pix), and the 06.FIT residuals showed the missing light.

This subtracts, from every pixel of img2extract_roman_psflist_simst.uvp.gz,
every measured star of the master list within RMAX pix of the pixel except
the star the pixel belongs to:

    pix - sum_k  F_k * ePSF(xref - x_k, yref - y_k)

  * positions x_k: the F146 master list (../../02.CMD/MATCHUP.F146.XYM.02),
    in the same reference frame as the xref, yref of the .uvp file
  * fluxes F_k: from the magnitudes of this filter
    (../../02.CMD/MATCHUP.<F>.XYM.02; mag 0 = not measured, not subtracted)
    with F = 10**(-0.4 (m - ZP)).  ZP is fitted on the PSF stars: their
    flux within 2.5 pix (minus the sky, a clipped mean of 8.5-13.5 pix as
    in uvp2psf, after the neighbors are subtracted) against their mag;
    iterated, since the neighbors change the fluxes
  * ePSF: the library PSF of the detector and filter (the PSF= that
    rst1pass was run with, read from a catalog of 03.LOC_TRANS/<F>),
    interpolated between its 5x5 fiducial PSFs to where the target is on
    the detector, and 0 beyond RMAX pix.  The library PSF has wings and
    does not depend on the PSF that is being built.

MORIA: with exposures on different detectors, library_psfs.py writes
IN.library_psf (the library PSF of the detector of each exposure, at the
target).  When it is here, the pixels of each exposure are corrected with
the library PSF of their own exposure.  Without it, one library PSF is used
for all of them, as before.

Not subtracted: stars that are not in the master list (saturated stars,
which rst1pass skips, and stars too faint to be found) and stars with mag 0
in this filter.

Writes img2extract_roman_psflist_simst_nbsub.uvp.gz, the same lines with
only the pixel value (column 3) changed; the input file is not touched, so
this can be rerun.  run_uvp2psf_simst_{1,2}.src use the _nbsub file when it
is there and newer than the input.

usage: python subtract_neighbors.py [--psf FILE] [--rmax 12]
"""
import argparse
import glob
import gzip
import os
import re
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

UVP_IN = "img2extract_roman_psflist_simst.uvp.gz"
UVP_OUT = "img2extract_roman_psflist_simst_nbsub.uvp.gz"
CMD = "../../02.CMD"
MASTER = "F146"
RAP = 2.5               # flux aperture (pix), as in uvp2psf
SKYIN, SKYOUT = 8.5, 13.5


def barsig(v):
    """uvp2psf's clipped mean (2.25 x mean |deviation|, 30 iterations)."""
    bar, sig = 0.0, 9e9
    for _ in range(30):
        k = np.abs(v - bar) <= 2.25 * sig
        if k.sum() > 0:
            bar = v[k].mean()
        if k.sum() > 1:
            sig = np.abs(v[k] - bar).sum() / (k.sum() - 1)
    return bar


def read_matchup(path):
    x, y, m = [], [], []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        c = s.split()
        x.append(float(c[0]))
        y.append(float(c[1]))
        m.append(float(c[2]))
    return np.array(x), np.array(y), np.array(m)


def library_psf_path(filt):
    """the PSF= of rst1pass, from a catalog header in 03.LOC_TRANS/<F>."""
    for cat in sorted(glob.glob(f"../../03.LOC_TRANS/{filt}/*.xympqrds")) + \
               sorted(glob.glob(f"../../01.XYM/{filt}/*.xympqrds")):
        with open(cat) as f:
            for line in f:
                if not line.startswith("#"):
                    break
                m = re.search(r"PSF=(\S+)", line)
                if m:
                    return m.group(1)
    return None


def library_psf(path, xdet, ydet):
    """the 101x101 ePSF of the 5x5 STDPSF cube, bilinear between the
    fiducials at the detector position (xdet, ydet), normalized to 1."""
    h = fits.getheader(path)
    cube = fits.getdata(path).astype(float)
    nx, ny = h["NXPSFS"], h["NYPSFS"]
    xf = np.array([h[f"IPSFX{i:02d}"] for i in range(1, nx + 1)], float)
    yf = np.array([h[f"JPSFY{j:02d}"] for j in range(1, ny + 1)], float)
    cube = cube.reshape(ny, nx, 101, 101)
    i = int(np.clip(np.searchsorted(xf, xdet) - 1, 0, nx - 2))
    j = int(np.clip(np.searchsorted(yf, ydet) - 1, 0, ny - 2))
    fx = np.clip((xdet - xf[i]) / (xf[i + 1] - xf[i]), 0, 1)
    fy = np.clip((ydet - yf[j]) / (yf[j + 1] - yf[j]), 0, 1)
    p = ((1 - fx) * (1 - fy) * cube[j, i] + fx * (1 - fy) * cube[j, i + 1]
         + (1 - fx) * fy * cube[j + 1, i] + fx * fy * cube[j + 1, i + 1])
    return p / (p.sum() / 16.0), (xf[i], xf[i + 1], yf[j], yf[j + 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--psf", help="library PSF (default: the PSF= of rst1pass)")
    ap.add_argument("--rmax", type=float, default=12.0,
                    help="neighbors are subtracted out to this many pix from "
                         "them (default 12, the extent of the PSF)")
    a = ap.parse_args()

    filt = os.path.basename(os.getcwd())
    if not os.path.isfile(UVP_IN):
        sys.exit(f"subtract_neighbors.py: {UVP_IN} is not here")
    lines = gzip.open(UVP_IN, "rt").read().splitlines()
    U = np.array([l.split() for l in lines], dtype=float)
    xr, yr, pix = U[:, 0], U[:, 1], U[:, 2]
    nim, ii, jj = U[:, 3].astype(int), U[:, 4], U[:, 5]
    du, dv, rr, nst = U[:, 8], U[:, 9], U[:, 10], U[:, 11].astype(int)
    stars = np.unique(nst)
    xs = {n: np.median((xr - du)[nst == n]) for n in stars}
    ys = {n: np.median((yr - dv)[nst == n]) for n in stars}

    # master list: positions from F146, mags from this filter (rows line up)
    mx, my, m146 = read_matchup(f"{CMD}/MATCHUP.{MASTER}.XYM.02")
    mf = m146 if filt == MASTER else read_matchup(f"{CMD}/MATCHUP.{filt}.XYM.02")[2]
    if len(mf) != len(mx):
        sys.exit(f"subtract_neighbors.py: MATCHUP.{filt}.XYM.02 does not line up "
                 f"with MATCHUP.{MASTER}.XYM.02")
    pos_ok = mx > -2000
    use = pos_ok & (mf != 0)
    tree = cKDTree(np.column_stack([mx[pos_ok], my[pos_ok]]))
    idx_pos = np.flatnonzero(pos_ok)

    # each star of the .uvp file in the master list (to leave it out)
    self_k, mag_s = {}, {}
    for n in stars:
        d, k = tree.query([xs[n], ys[n]])
        k = idx_pos[k]
        self_k[n] = k if d < 1.0 else -1
        mag_s[n] = mf[k] if d < 1.0 else 0.0

    # the library PSF, where the target is on the detector
    path = a.psf or library_psf_path(filt)
    if not path or not os.path.isfile(path):
        sys.exit("subtract_neighbors.py: no library PSF (give --psf)")
    s1 = nst == stars[0]
    xdet, ydet = np.median(ii[s1]) - 1, np.median(jj[s1]) - 1
    P, box = library_psf(path, xdet, ydet)
    print(f"subtract_neighbors.py: {filt}, {len(stars)} stars, {len(lines)} pixels")
    print(f"  library PSF {path}\n  at detector ({xdet:.0f}, {ydet:.0f}), "
          f"between fiducials x {box[0]:.0f}-{box[1]:.0f}, y {box[2]:.0f}-{box[3]:.0f}")

    # MORIA: the library PSF of each exposure (IN.library_psf), else P for all
    psf_of = {e: P for e in np.unique(nim)}
    if os.path.isfile("IN.library_psf"):
        for line in open("IN.library_psf"):
            w = line.split()
            if len(w) >= 2 and not line.startswith("#"):
                psf_of[int(w[0])] = fits.getdata(w[1]).astype(float)
        # the profile printed below is compared with the PSF of the first exposure
        P = psf_of[min(psf_of)]
        print("  library PSF of each exposure from IN.library_psf (the line above is "
              f"only for one PSF; the profile below is compared with exposure {min(psf_of):03d})")

    def epsf(dx, dy, e=None):
        """the library PSF at (dx, dy); e = the exposure of each pixel
        (an array, or one number), None = P."""
        dx, dy = np.asarray(dx, float), np.asarray(dy, float)
        if e is None:
            v = map_coordinates(P, [50 + 4 * dy, 50 + 4 * dx], order=3, mode="constant")
        else:
            e = np.broadcast_to(e, dx.shape)
            v = np.zeros(dx.shape)
            for k in np.unique(e):
                s = e == k
                v[s] = map_coordinates(psf_of[k], [50 + 4 * dy[s], 50 + 4 * dx[s]],
                                       order=3, mode="constant")
        v[np.hypot(dx, dy) > a.rmax] = 0.0
        return v

    # neighbors of each star: measured stars within (extraction radius +
    # rmax) of it, except itself
    rext = rr.max() + 1
    nbrs = {}
    for n in stars:
        k = np.array(tree.query_ball_point([xs[n], ys[n]], rext + a.rmax), int)
        k = idx_pos[k]
        nbrs[n] = k[(k != self_k[n]) & use[k]]

    # the ePSF of each neighbor at each pixel (fixed), times its flux later
    rows, cols, vals = [], [], []
    for n in stars:
        sel = np.flatnonzero(nst == n)
        for k in nbrs[n]:
            dx, dy = xr[sel] - mx[k], yr[sel] - my[k]
            near = np.hypot(dx, dy) <= a.rmax
            if near.any():
                rows.append(sel[near])
                cols.append(np.full(near.sum(), k))
                vals.append(epsf(dx[near], dy[near], nim[sel][near]))
    rows, cols, vals = (np.concatenate(v) for v in (rows, cols, vals))

    def model(zp):
        flux = 10 ** (-0.4 * (mf[cols] - zp))
        return np.bincount(rows, weights=vals * flux, minlength=len(pix))

    # ZP from the stars of the list (all but the target), iterated
    psfstars = [n for n in stars if n != stars[0] and mag_s[n] != 0]
    zp = 0.0
    for it in range(6):
        clean = pix - (model(zp) if it > 0 else 0.0)
        zps = []
        for n in psfstars:
            fl = []
            for e in np.unique(nim[nst == n]):
                s = (nst == n) & (nim == e)
                sky = barsig(clean[s & (rr > SKYIN) & (rr < SKYOUT)])
                c = s & (rr < RAP)
                f = (clean[c] - sky).sum() / epsf(du[c], dv[c], e).sum()
                if f > 0:
                    fl.append(f)
            if fl:
                zps.append(mag_s[n] + 2.5 * np.log10(np.median(fl)))
        zps = np.array(zps)
        new = np.median(zps)
        print(f"  ZP iteration {it}: {new:.4f} (scatter over {len(zps)} PSF stars "
              f"{1.4826 * np.median(np.abs(zps - new)):.3f} mag)")
        if it > 0 and abs(new - zp) < 1e-3:
            zp = new
            break
        zp = new

    nb = model(zp)
    clean = pix - nb
    nn = np.array([len(nbrs[n]) for n in stars])
    print(f"  neighbors subtracted per star: median {np.median(nn):.0f} "
          f"(min {nn.min()}, max {nn.max()}); "
          f"{np.sum(pos_ok & (mf == 0))} master stars have no {filt} mag")
    for lo, hi in ((0, RAP), (RAP, 5), (5, SKYIN), (SKYIN, SKYOUT)):
        s = (rr >= lo) & (rr < hi)
        print(f"  r {lo:4.1f}-{hi:4.1f} pix: neighbor light subtracted, median "
              f"{np.median(nb[s]):7.3f}, mean {nb[s].mean():7.3f} DN/s per pixel")

    # what the PSF builder will see: stacked (pix - sky) / flux of the PSF stars
    print("  stacked PSF-star profile, clipped mean as in uvp2psf "
          "(before -> after; library ePSF):")
    for lo, hi in ((2.5, 3), (3, 4), (4, 5), (5, 6.5), (6.5, 8.5)):
        out = []
        for img in (pix, clean):
            v = []
            for n in psfstars:
                for e in np.unique(nim[nst == n]):
                    s = (nst == n) & (nim == e)
                    sky = barsig(img[s & (rr > SKYIN) & (rr < SKYOUT)])
                    z = (img[s & (rr < RAP)] - sky).sum()
                    t = s & (rr >= lo) & (rr < hi)
                    if z > 0:
                        v.append((img[t] - sky) / z)
            out.append(barsig(np.concatenate(v)))
        g = np.linspace(-12.5, 12.5, 101)
        gx, gy = np.meshgrid(g, g)
        gr = np.hypot(gx, gy)
        lib = P[(gr >= lo) & (gr < hi)].mean() / (P[gr < RAP].sum() / 16)
        print(f"    r {lo:3.1f}-{hi:3.1f}: {out[0]:+.5f} -> {out[1]:+.5f}   ({lib:+.5f})")

    with gzip.open(UVP_OUT, "wt") as f:
        for line, v in zip(lines, clean):
            f.write(line[:21] + f"{v:12.4f}" + line[33:] + "\n")
    print(f"  wrote {UVP_OUT}")


if __name__ == "__main__":
    main()
