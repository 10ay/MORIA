#!/usr/bin/env python
"""
Write the TAN-SIP WCS of a Roman _cal.asdf as FITS header cards, for
img2sam_roman (run_img2sam.src runs it for exposure 001).

img2sam_roman reads the pixels of a _cal.asdf itself, but an ASDF file has
no FITS WCS, and the output WCS of the stack is fitted to the TAN-SIP WCS
of exposure 001.  This fits that TAN-SIP to the gwcs of the file
(roman.meta.wcs), the same way add_wcs.py / roman2fits do (gwcs
to_fits_sip over the full detector, max error 0.01 pix), and writes the
cards as 80-character lines to <name>.wcshdr in the current directory
(<name> = the file name without the .asdf), where img2sam_roman looks
for them.

The gwcs of the _cal.asdf agrees with the _wcs.asdf one that roman2fits
uses to ~1e-4 mas (matchup_radec.py uses it too).

usage: python asdf_wcs_hdr.py IMAGE_cal.asdf [...]
"""
import os
import sys
import warnings

import asdf
import numpy as np
from astropy.wcs import WCS, FITSFixedWarning

# structural keywords that to_fits_sip() may return; not WCS
STRUCTURAL = {"SIMPLE", "XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2",
              "EXTEND", "PCOUNT", "GCOUNT"}
MAX_PIX_ERROR = 0.01


def wcs_cards(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")    # tag/version warnings of the reader
        with asdf.open(path, lazy_load=True) as af:
            gw = af["roman"]["meta"]["wcs"]
            ny, nx = af["roman"]["data"].shape
            hdr = gw.to_fits_sip(bounding_box=((-0.5, nx - 0.5), (-0.5, ny - 0.5)),
                                 max_pix_error=MAX_PIX_ERROR,
                                 max_inv_pix_error=MAX_PIX_ERROR)
            # check: max sky difference between the TAN-SIP and the gwcs
            x, y = np.meshgrid(np.linspace(0, nx - 1, 60), np.linspace(0, ny - 1, 60))
            x, y = x.ravel(), y.ravel()
            ra_g, dec_g = gw(x, y)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        ra_f, dec_f = WCS(hdr).all_pix2world(x, y, 0)
    dsky = np.hypot((ra_f - ra_g) * np.cos(np.radians(dec_g)), dec_f - dec_g) * 3.6e6
    cards = [c for c in hdr.cards if c.keyword not in STRUCTURAL and c.keyword]
    return cards, float(np.nanmax(dsky)), hdr.get("A_ORDER")


def main():
    files = sys.argv[1:]
    if not files:
        sys.exit(__doc__)
    for path in files:
        if not path.endswith(".asdf"):
            sys.exit(f"asdf_wcs_hdr.py: {path} is not an .asdf")
        cards, dsky, order = wcs_cards(path)
        out = os.path.basename(path).removesuffix(".asdf") + ".wcshdr"
        with open(out, "w") as f:
            for c in cards:
                f.write(c.image[:80].ljust(80) + "\n")
            f.write("END".ljust(80) + "\n")
        print(f"asdf_wcs_hdr.py: {out}: {len(cards)} cards, TAN-SIP order "
              f"{order}, max |SIP - gwcs| {dsky:.1e} mas")


if __name__ == "__main__":
    main()
