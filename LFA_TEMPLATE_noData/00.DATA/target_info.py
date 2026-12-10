#!/usr/bin/env python
"""
Where the target is in the downloaded images, before 01.XYM.

    python target_info.py RA DEC
    python target_info.py 267.982875 -29.989731
    python target_info.py 17:51:55.89 -29:59:23.03

RA and Dec in degrees, or sexagesimal (hours for RA).  Run it in 00.DATA/
(or anywhere: it looks next to itself) after roman2fits, before or after
make_dumo_fits.py -- only the WCS is used.

For every filter <F> (F146, F213, F087) it reads 00.DATA/<F>/*_cal.fits
and prints:
  * per image: the detector, the raw pixel position of the target (1-indexed,
    as in the rst1pass catalogs; from the TAN-SIP WCS of the SCI header),
    its distance from the nearest chip edge, and whether SCI is data or
    data+dumo
  * images that do NOT contain the target, are on another detector than
    the rest of the filter, or have another FILTER: move them out of
    00.DATA/<F>/ (the rst1pass command of 01.commands uses one PSF= and
    GDC= per filter)
  * the DET to set in 01.commands, and whether the library PSF and GDC
    files for it exist
  * the expected position of the target in the master frame (= the
    distortion-corrected frame of the first F146 exposure, alphabetical
    order, the pass-1 reference of run_all.src): what 02.commands step 1
    looks for in MATCHUP.F146.XYM.02.  The MATCHUP frame is that
    exposure's GDC frame to ~0.02 pix (MB19008), so the error is the WCS's
    (Gaia-tied: a fraction of a pixel).
"""
import argparse
import glob
import os
import re
import sys
import warnings

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "xym_source_files"))
from roman_gdc import load  # noqa: E402

FILTERS = ("F146", "F213", "F087")
MASTER = "F146"
LIB = "/Users/skterry/code/fortran/rst"
NPIX = 4088
BOX = 350      # make_IN_files.src (03.LOC_TRANS): +-BOX pix around the target
FAR = 500      # pix off the chip beyond which the SIP is not inverted


def psf_file(filt, det):
    return f"{LIB}/PSFs/{filt}/{filt}_{det}_stdpsf_101.fits"


def gdc_file(det):
    return f"{LIB}/GDCs/STDGDC_ROMAN_{det}.fits"


def coord(ra, dec):
    try:
        return SkyCoord(float(ra) * u.deg, float(dec) * u.deg)
    except ValueError:
        return SkyCoord(ra, dec, unit=(u.hourangle, u.deg))


def locate(path, c):
    """detector, filter, raw x, y (1-indexed), SCIARRAY of one image."""
    with fits.open(path) as h:
        det = h[0].header.get("DETECTOR", "?")
        flt = h[0].header.get("FILTER", "?")
        sci = h["SCI"].header
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            w = WCS(sci)
        # the SIP inversion diverges far off the chip: there the linear
        # TAN position is good enough to say "not on this image"
        x, y = w.wcs_world2pix(c.ra.deg, c.dec.deg, 1)
        if -FAR < x < NPIX + FAR and -FAR < y < NPIX + FAR:
            x, y = w.all_world2pix(c.ra.deg, c.dec.deg, 1)
        return det, flt, float(x), float(y), sci.get("SCIARRAY", "data")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("ra")
    p.add_argument("dec")
    p.add_argument("--filters", nargs="+", default=FILTERS)
    # a Dec like -29:59:23.03 is not a number, so argparse takes it for
    # an option: hand the coordinates over after "--"
    argv = sys.argv[1:]
    pos = [v for v in argv if re.match(r"^[-+]?[\d.]", v)]
    a = p.parse_args([v for v in argv if v not in pos] + ["--"] + pos)
    c = coord(a.ra, a.dec)
    print(f"target: RA {c.ra.deg:.6f} Dec {c.dec.deg:.6f}  "
          f"({c.to_string('hmsdms', sep=':', precision=2)})")

    dets, first_master = {}, None
    for filt in a.filters:
        files = sorted(glob.glob(os.path.join(HERE, filt, "*_cal.fits")))
        print(f"\n{filt}: {len(files)} images in 00.DATA/{filt}/")
        if not files:
            if glob.glob(os.path.join(HERE, filt, "ASDFs", "*_cal.asdf")):
                print(f"  only _cal.asdf files: run roman2fits in 00.DATA/{filt}/ASDFs "
                      f"and move the _cal.fits up to 00.DATA/{filt}/ (00.commands)")
            continue
        rows = []
        for f in files:
            det, flt, x, y, arr = locate(f, c)
            edge = min(x - 1, y - 1, NPIX - x, NPIX - y)
            rows.append((os.path.basename(f), det, x, y, edge, arr, flt))
            print(f"  {rows[-1][0]:44s} {det} {flt}  x {x:8.2f}  y {y:8.2f}  "
                  f"edge {edge:7.1f}  {arr}")
        if filt == MASTER:
            first_master = rows[0]

        on = [r for r in rows if r[4] >= 0 and r[6] == filt]
        off = [r for r in rows if r[4] < 0 or r[6] != filt]
        if not on:
            print(f"  PROBLEM: the target is in none of the {filt} images")
            continue
        det_on = sorted({r[1] for r in on})
        det = max(det_on, key=lambda d: sum(r[1] == d for r in on))
        dets[filt] = det
        keep = [r for r in on if r[1] == det]
        print(f"  target on {len(keep)} of {len(rows)} images, detector {det}; "
              f"raw x {np.median([r[2] for r in keep]):.1f} "
              f"(range {np.ptp([r[2] for r in keep]):.1f}), "
              f"y {np.median([r[3] for r in keep]):.1f} "
              f"(range {np.ptp([r[3] for r in keep]):.1f})")
        move = off + [r for r in on if r[1] != det]
        if move:
            print(f"  MOVE these {len(move)} out of 00.DATA/{filt}/ (target not on "
                  f"them, another detector than {det}, or not {filt}):")
            for r in move:
                print(f"    {r[0]}  {r[1]} {r[6]}")
        near = [r for r in keep if r[4] < BOX]
        if near:
            print(f"  note: {len(near)} image(s) have the target within {BOX} pix "
                  f"of the chip edge (min {min(r[4] for r in near):.0f}): the "
                  f"star lists of 02.CMD will be lopsided; fewer PSF stars")

    if not dets:
        return
    print("\nlibrary files (01.commands rst1pass PSF= and GDC=):")
    for filt, det in dets.items():
        for label, path in (("PSF", psf_file(filt, det)), ("GDC", gdc_file(det))):
            ok = "ok" if os.path.isfile(path) else "MISSING"
            print(f"  {filt} {label} {path}  {ok}")
    if len(set(dets.values())) > 1:
        print(f"  WARNING: the filters are on different detectors {dets}; "
              f"set DET per filter in 01.commands")
    print(f"\n01.commands:  DET={next(iter(dets.values()))}")

    if first_master and first_master[1] in (dets.get(MASTER),):
        name, det, x, y, edge = first_master[:5]
        xc, yc = load(gdc_file(det)).forward(x, y) if os.path.isfile(gdc_file(det)) \
            else (np.nan, np.nan)
        if edge >= 0 and np.isfinite(xc) and xc > -9000:
            print(f"02.commands step 1: expected master-frame position x {float(xc):.1f}, "
                  f"y {float(yc):.1f}  (GDC-corrected frame of {name}; raw "
                  f"{x:.1f}, {y:.1f})")
        else:
            print(f"02.commands step 1: the first {MASTER} image ({name}) does not "
                  f"contain the target; move it out first (it is the master frame)")
    elif first_master:
        print(f"02.commands step 1: the first {MASTER} image ({first_master[0]}) is "
              f"not on detector {dets.get(MASTER)}; move it out first")


if __name__ == "__main__":
    main()
