#!/usr/bin/env python
"""
EXTRACT_PSF step 0a (MORIA): the library PSF of every exposure, for
exposures on different detectors.

Every exposure gets the library PSF (Jay Anderson's STDPSF) of its own
detector and filter, the PSF= that rst1pass was run with (read from the
header of the exposure's catalog in 03.LOC_TRANS/<F>), interpolated
between its 5x5 fiducial PSFs to where the target is on that detector
(the median raw pixel of the target's pixels in that exposure, from
img2extract_roman_psflist_simst.uvp.gz).  Normalized to a total of 1
(sum of the 4x supersampled grid = 16).

Writes
    libpsf_NNN.fits   the 101x101 library PSF of exposure NNN
    IN.library_psf    one line per exposure: NNN libpsf_NNN.fits

uvp2psf_roman, uvp2tri_roman (06.FIT) and subtract_neighbors.py read
IN.library_psf.  The PSF they use for exposure NNN is the PSF that is
built plus (library PSF of NNN - library PSF of exposure 001), so the
built PSF is that of the detector of exposure 001, and the difference
between the detectors comes from the library.  When all exposures are
on one detector the difference is 0 and nothing changes.

usage: python library_psfs.py
"""
import gzip
import os
import re
import sys

import numpy as np
from astropy.io import fits

UVP = "img2extract_roman_psflist_simst.uvp.gz"


def catalog_psf(catalog):
    """the PSF= of rst1pass, from the header of a catalog."""
    with open(catalog, errors="replace") as f:
        for line in f:
            if not line.startswith("#"):
                break
            m = re.search(r"PSF=(\S+)", line)
            if m:
                return m.group(1)
    return None


def library_psf(path, xdet, ydet):
    """the 101x101 ePSF of the 5x5 STDPSF cube, bilinear between the
    fiducials at the detector position (xdet, ydet), normalized to 1
    (as in subtract_neighbors.py)."""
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
    return p / (p.sum() / 16.0)


def main():
    filt = os.path.basename(os.getcwd())
    loc = f"../../03.LOC_TRANS/{filt}"
    if not os.path.isfile(UVP):
        sys.exit(f"library_psfs.py: {UVP} is not here")

    # the image of each exposure number
    images = {}
    for line in open(f"{loc}/IN.img2sam_roman"):
        w = line.split()
        if len(w) >= 2 and not line.startswith("#"):
            images[int(w[0])] = os.path.basename(w[1])

    # the target's raw pixel in each exposure (star 1 of the .uvp file)
    U = np.array([l.split()[:12] for l in gzip.open(UVP, "rt")], dtype=float)
    target = U[:, 11] == 1

    lines = []
    for nim in sorted(images):
        s = target & (U[:, 3] == nim)
        if not s.any():
            sys.exit(f"library_psfs.py: no pixels of the target in exposure {nim}")
        xdet, ydet = np.median(U[s, 4]) - 1, np.median(U[s, 5]) - 1
        catalog = f"{loc}/{images[nim].replace('.fits', '.xympqrds')}"
        path = catalog_psf(catalog)
        if not path or not os.path.isfile(path):
            sys.exit(f"library_psfs.py: no library PSF (PSF=) in {catalog}")
        out = f"libpsf_{nim:03d}.fits"
        fits.writeto(out, library_psf(path, xdet, ydet).astype(np.float32),
                     overwrite=True)
        lines.append(f"{nim:03d} {out}\n")
        print(f"  {nim:03d} {images[nim]}: {os.path.basename(path)} "
              f"at ({xdet:.0f}, {ydet:.0f}) -> {out}")
    with open("IN.library_psf", "w") as f:
        f.writelines(lines)
    print(f"library_psfs.py: {filt}, wrote IN.library_psf ({len(lines)} exposures)")


if __name__ == "__main__":
    main()
