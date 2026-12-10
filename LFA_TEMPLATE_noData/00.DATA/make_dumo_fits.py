#!/usr/bin/env python
"""
Make the _cal.fits images with SCI = data + dumo for the whole pipeline.

romancal (1.0.2) writes a 'dumo' array into the _cal.asdf files:
    dumo = slopes_alt - data
where slopes_alt is the ramp slope with uniform (read-noise-limited)
weights over all resultants, and data is the likelihood ('likely') fit.
So data + dumo = the uniform-weight slope.  The uniform-weight slope
ignores every DQ flag (saturation, jumps), and dumo is stored as float16:
some pixels are NaN or +-inf.

SCI = data + dumo, except SCI = data where the DQ has SATURATED (2) or
JUMP_DET (4), or dumo is NaN/inf.  (First version, 2026-10-29: fallback
only for NaN/inf.  That flattened the cores of every star brighter than
about -10 (F146): the uniform-weight slope uses the saturated resultants,
40-95% low above ~1000 DN/s, and rst1pass lost all of them, so xym2mat
could not match.  SATURATED alone flags only 24% of those pixels;
SATURATED or JUMP_DET flags 99.8% -- the likelihood fit marks a jump where
it cut the ramp, saturation onset included -- and also takes the cosmic
rays that data + dumo puts back out.  About 85% of the pixels keep
data + dumo.)

For each filter <F> with a 00.DATA/<F>/ASDFs/ directory:
  * the current (data-only) <F>/NAME_cal.fits are moved to <F>/data_only/
    (once; they are the templates)
  * NAME_cal.fits is written again in <F>/: the primary header, the SCI
    header (with the Gaia-fitted TAN-SIP WCS of add_wcs.py), DQ and ERR
    are copied from the template; only the SCI pixels change.  The
    script checks that the template SCI is the ASDF 'data' array.
  * SCI header: SCIARRAY = 'data+dumo', NDUMOFIX = pixels where SCI =
    data (SATURATED, JUMP_DET or dumo NaN/inf)

ERR is unchanged: it is the error of the likelihood fit (the files have
none for the uniform-weight slope).

usage: python make_dumo_fits.py              (every filter with ASDFs/)
       python make_dumo_fits.py F213 F087    (only these)
"""
import glob
import os
import shutil
import sys
import warnings

import asdf
import numpy as np
from asdf.exceptions import AsdfConversionWarning, AsdfPackageVersionWarning
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
# DQ bits where SCI stays data: SATURATED (2), JUMP_DET (4)
FALLBACK_DQ = 2 | 4


def convert(filt):
    adir = os.path.join(HERE, filt, "ASDFs")
    odir = os.path.join(HERE, filt, "data_only")
    files = sorted(glob.glob(os.path.join(adir, "*_cal.asdf")))
    if not files:
        print(f"{filt}: no *_cal.asdf in {adir}")
        return
    os.makedirs(odir, exist_ok=True)
    print(f"{filt}: {len(files)} _cal.asdf files")
    for f in files:
        name = os.path.basename(f).replace(".asdf", ".fits")
        out = os.path.join(HERE, filt, name)
        tmpl = os.path.join(odir, name)
        if not os.path.isfile(tmpl):
            if not os.path.isfile(out):
                print(f"  {name}: no data-only FITS to copy the headers and WCS "
                      f"from (run roman2fits on it first); skipped")
                continue
            shutil.move(out, tmpl)

        # the astro env's asdf is older than the one that wrote the files
        # and has no roman_datamodels schemas for them: asdf warns that it
        # reads the tree as plain Python, which is all this script needs
        # (only three arrays; the template check below catches a misread)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", AsdfConversionWarning)
            warnings.simplefilter("ignore", AsdfPackageVersionWarning)
            with asdf.open(f, lazy_load=False, memmap=False) as af:
                r = af.tree["roman"]
                data = np.array(r["data"], dtype=np.float32)
                dumo = np.array(r["dumo"], dtype=np.float32)
                dq = np.array(r["dq"], dtype=np.uint32)

        with fits.open(tmpl) as h:
            sci0 = h["SCI"].data
            same = np.array_equal(np.nan_to_num(sci0, nan=-9e9),
                                  np.nan_to_num(data, nan=-9e9))
            if not same:
                print(f"  {name}: WARNING the data-only SCI is not the ASDF data "
                      f"array; skipped")
                continue
            bad = ~np.isfinite(dumo) | ((dq & FALLBACK_DQ) > 0)
            sci = np.where(bad, data, data + dumo).astype(np.float32)

            hdus = [fits.PrimaryHDU(header=h[0].header)]
            for e in h[1:]:
                if e.name == "SCI":
                    hd = e.header.copy()
                    hd["SCIARRAY"] = ("data+dumo", "uniform-weight slope (romancal dumo)")
                    hd["NDUMOFIX"] = (int(bad.sum()), "pixels SCI = data: SAT/JUMP or dumo NaN")
                    hd.add_history("SCI = data + dumo from " + os.path.basename(f)
                                   + " (make_dumo_fits.py); data where DQ SATURATED"
                                   + " or JUMP_DET or dumo NaN/inf")
                    hdus.append(fits.ImageHDU(sci, header=hd, name="SCI"))
                else:
                    hdus.append(e.copy())
            fits.HDUList(hdus).writeto(out, overwrite=True)

        d = (sci - data)[np.isfinite(sci) & np.isfinite(data)]
        print(f"  {name}: SCI = data in {bad.sum()} pixels ({bad.mean():.1%}); "
              f"SCI - data median {np.median(d):+.4f}, 1-99% "
              f"{np.percentile(d, 1):+.2f}..{np.percentile(d, 99):+.2f} DN/s")


def main():
    filts = sys.argv[1:] or sorted(os.path.basename(os.path.dirname(d))
                                   for d in glob.glob(os.path.join(HERE, "F*", "ASDFs")))
    for filt in filts:
        convert(filt)


if __name__ == "__main__":
    main()
