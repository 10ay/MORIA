#!/usr/bin/env python
"""
Add RA and Dec to the MATCHUP files of xym2bar pass 2 (run_all.src runs it).

The MATCHUP x,y are in the distortion-corrected frame of the first exposure,
which has no WCS of its own, so the sky positions come from the exposures:
for every MATCHUP star and every catalog of IN.xym2bar.2, LNK.nnn has the
raw (detector) position of the star in that exposure -- measured (columns
4-5) where xym2bar matched it, predicted from the master position (columns
13-14) where it did not.  Each raw position goes through the TAN-SIP WCS of
the SCI header of that exposure's _cal.fits (the Gaia-fitted WCS of
add_wcs.py), and the RA/Dec are averaged over the exposures that measured
the star (over all of them, with the predicted positions, if none did --
e.g. a master star with mag 0 in a second filter).

The r,d columns of the rst1pass catalogs are not used: rst1pass puts the
GDC-corrected x,y through the linear CD matrix of the header and leaves out
the SIP terms, which is off by ~2" rms (up to ~5") on a WFI chip, the same
in every exposure.

Four columns are added to the end of each star line (before a "#target"
or other comment, if there is one):

    (18) RA     deg
    (19) Dec    deg
    (20) rsig   rms scatter of the per-exposure RA (times cos Dec), mas
    (21) dsig   rms scatter of the per-exposure Dec, mas
                (0 with one exposure; 9999 and RA = Dec = 0 if there is no
                usable position)

FITS or ASDF images: when rst1pass was run on the _cal.asdf files
(01_asdf.commands), "# FILENAME:" is an .asdf, and its WCS is the gwcs
of the file itself (roman.meta.wcs), evaluated at x-1, y-1 (gwcs is
0-indexed); it agrees with the TAN-SIP of the roman2fits _cal.fits to
~1e-4 mas.  A _cal.fits image (01.commands) uses its SCI TAN-SIP WCS.

The image of each catalog is the "# FILENAME:" of its header (the path
rst1pass was given, relative to this directory), else <name>.fits (then
<name>.asdf) in ../DATA, ../<name>_DATA (this is <name>_XYM),
../../00.DATA/<filter> or ../../DATA/<filter>, or in their ASDFs/.

usage: python matchup_radec.py MATCHUP.XYM.02 MATCHUP.F146.XYM.02 ...
"""
import os
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

BAD = 9999.0


def image_of(cat):
    """the _cal.fits or _cal.asdf that the rst1pass catalog cat was made from"""
    name = None
    for line in open(cat):
        if not line.startswith("#"):
            break
        if line.startswith("# FILENAME:"):
            name = line.split(":", 1)[1].strip()
            break
    here = os.path.basename(os.getcwd())
    stem = os.path.basename(cat).removesuffix(".xympqrds")
    dirs = ("../DATA", f"../{here.removesuffix('_XYM')}_DATA",
            f"../../00.DATA/{here}", f"../../DATA/{here}")
    base = stem + ".fits"
    for f in [name] + [os.path.join(d, stem + ext) for ext in (".fits", ".asdf")
                       for d in dirs + tuple(os.path.join(d, "ASDFs") for d in dirs)]:
        if f and os.path.isfile(f):
            return f
    sys.exit(f"matchup_radec.py: no image for {cat} (FILENAME {name}, {base})")


def asdf_pix2world(img, x, y):
    """RA, Dec of the 1-indexed raw x, y through the gwcs of a _cal.asdf"""
    import asdf
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")    # tag/version warnings of the reader
        with asdf.open(img, lazy_load=True) as af:
            r, d = af["roman"]["meta"]["wcs"](np.asarray(x) - 1, np.asarray(y) - 1)
    return np.asarray(r, float), np.asarray(d, float)


def read_lnk(path):
    """raw x, y (measured or predicted), found flag and star ID per line"""
    x, y, found, ids = [], [], [], []
    for line in open(path):
        c = line.split()
        if not c:
            continue
        xm, ym = float(c[3]), float(c[4])
        ok = xm != 0 or ym != 0
        x.append(xm if ok else float(c[12]))
        y.append(ym if ok else float(c[13]))
        found.append(ok)
        ids.append(c[14])
    return np.array(x), np.array(y), np.array(found), np.array(ids)


def radec():
    """RA, Dec, rsig, dsig and star IDs of the LNK files"""
    cats = [l.split()[:2] for l in open("IN.xym2bar.2")
            if l[:1].isdigit() and not l.startswith("000 ")]
    ras, des, found, ids = [], [], [], None
    for n, cat in cats:
        x, y, f, i = read_lnk(f"LNK.{n}")
        if ids is None:
            ids = i
        elif not np.array_equal(i, ids):
            sys.exit(f"matchup_radec.py: LNK.{n} does not have the stars of "
                     f"LNK.{cats[0][0]} in the same order")
        img = image_of(cat)
        # rst1pass positions are 1-indexed (pixel centers at integers)
        if img.endswith(".asdf"):
            r, d = asdf_pix2world(img, x, y)
        else:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", FITSFixedWarning)
                w = WCS(fits.getheader(img, "SCI"))
            r, d = w.all_pix2world(x, y, 1)
        # a predicted position far off the chip is not usable
        bad = (x < -2000) | (x > 6000) | (y < -2000) | (y > 6000)
        r[bad] = d[bad] = np.nan
        ras.append(r)
        des.append(d)
        found.append(f & ~bad)
    ras, des, found = np.array(ras), np.array(des), np.array(found)
    # the exposures that measured the star, or all of them if none did
    use = np.where(found.any(0), found, np.isfinite(ras))
    nuse = use.sum(0)
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        # RA relative to a usable value of the star, so 0/360 does not matter
        r0 = np.nanmax(np.where(use, ras, np.nan), axis=0)
        dra = (ras - r0 + 180) % 360 - 180
        dra_bar = np.nansum(np.where(use, dra, 0), 0) / nuse
        ra = (r0 + dra_bar) % 360
        dec = np.nansum(np.where(use, des, 0), 0) / nuse
        cosd = np.cos(np.radians(dec))
        rsig = np.sqrt(np.nansum(np.where(use, (dra - dra_bar)**2, 0), 0) / nuse) \
            * cosd * 3.6e6
        dsig = np.sqrt(np.nansum(np.where(use, (des - dec)**2, 0), 0) / nuse) * 3.6e6
    none = nuse == 0
    ra[none] = dec[none] = 0
    rsig[none] = dsig[none] = BAD
    return ra, dec, rsig, dsig, ids


def add_columns(path, ra, dec, rsig, dsig, ids):
    lines = open(path).read().splitlines()
    head ={"dots": " ............. ............. ....... .......",
            "names": "            RA           Dec    rsig    dsig",
            "nums": "          (18)          (19)    (20)    (21)"}
    out, k = [], 0
    for l in lines:
        if l.startswith("#"):
            if l.startswith("#....") and k == 0:
                l += head["dots"]
            elif "xbar" in l:
                l += head["names"]
            elif "(01)" in l:
                l += head["nums"]
            out.append(l)
            continue
        if not l.strip():
            out.append(l)
            continue
        data, sep, comment = l.partition("#")
        data = data.rstrip()
        sid = data.split()[11]
        if k >= len(ids) or sid != ids[k]:
            sys.exit(f"matchup_radec.py: star line {k + 1} of {path} is {sid}, "
                     f"the LNK files have {ids[k] if k < len(ids) else 'no more stars'}")
        new = (f"{data} {ra[k]:13.8f} {dec[k]:13.8f} {min(rsig[k], BAD):7.2f} "
               f"{min(dsig[k], BAD):7.2f}")
        out.append(new + (" " + sep + comment if sep else ""))
        k += 1
    if k != len(ids):
        sys.exit(f"matchup_radec.py: {path} has {k} stars, the LNK files {len(ids)}")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def main():
    files = sys.argv[1:]
    if not files:
        sys.exit(__doc__)
    for f in files:
        if any(l.startswith("#") and "(18)" in l for l in open(f)):
            sys.exit(f"matchup_radec.py: {f} already has RA/Dec (column 18)")
    ra, dec, rsig, dsig, ids = radec()
    ok = rsig < BAD
    print(f"matchup_radec.py: {ok.sum()} of {len(ok)} stars with RA/Dec; "
          f"median rsig {np.median(rsig[ok]):.1f} dsig {np.median(dsig[ok]):.1f} mas")
    for f in files:
        add_columns(f, ra, dec, rsig, dsig, ids)
        print(f"matchup_radec.py: RA/Dec added to {f} (columns 18-21)")


if __name__ == "__main__":
    main()
