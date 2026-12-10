#!/usr/bin/env python
"""
Join the photometry of the three MATCHUP files of this directory into one
catalog, MATCHUP.MASTER.XYM: one line per star of the F146 master list, in
the same order, with the columns

    (01) xbar   (02) xsig   (03) ybar   (04) ysig       F146 MATCHUP
    (05) m146   (06) s146                               F146 mbar, msig
    (07) m213   (08) s213                               F213 mbar, msig
    (09) m087   (10) s087                               F087 mbar, msig
    (11) RA     (12) Dec    (deg)                       F146 MATCHUP (18-19)

The first line is a header (starting with #) with the column names.  The
MATCHUP.<F>.XYM.02 files have the same stars in the same order (F213 and
F087 were run against the F146 master list with "xym2bar I"); the script
checks that the N-IDs (column 12) agree on every line.  mbar = 0 and msig
= 9 are kept as they are: not measured in at least NFRAC% of that filter's
exposures.  A comment at the end of an F146 line (e.g. "#target") is kept.

usage: python make_master_matchup.py
"""
import sys
from pathlib import Path

FILTERS = ("F146", "F213", "F087")
OUT = "MATCHUP.MASTER.XYM"


def read(f):
    """the split star lines (and their comments) of MATCHUP.<f>.XYM.02"""
    path = Path(f"MATCHUP.{f}.XYM.02")
    if not path.is_file():
        sys.exit(f"make_master_matchup.py: no {path}")
    rows, notes = [], []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        data, sep, note = line.rstrip("\n").partition("#")
        rows.append(data.split())
        notes.append(sep + note)
    return rows, notes


def main():
    cat = {f: read(f) for f in FILTERS}
    s146, notes = cat["F146"]
    if len(s146[0]) < 19:
        sys.exit("make_master_matchup.py: MATCHUP.F146.XYM.02 has no RA/Dec "
                 "(columns 18-19); run matchup_radec.py in 01.XYM first")
    for f in FILTERS[1:]:
        rows = cat[f][0]
        if len(rows) != len(s146):
            sys.exit(f"make_master_matchup.py: MATCHUP.{f}.XYM.02 has {len(rows)} "
                     f"stars, MATCHUP.F146.XYM.02 {len(s146)}")
        for k, (a, b) in enumerate(zip(s146, rows)):
            if a[11] != b[11]:
                sys.exit(f"make_master_matchup.py: star line {k + 1} is {a[11]} in "
                         f"MATCHUP.F146.XYM.02 but {b[11]} in MATCHUP.{f}.XYM.02")

    with open(OUT, "w") as fo:
        fo.write("#   xbar        xsig        ybar        ysig        m146        s146"
                 "        m213        s213        m087        s087"
                 "            RA           Dec\n")
        for k, a in enumerate(s146):
            b, c = cat["F213"][0][k], cat["F087"][0][k]
            v = [a[0], a[3], a[1], a[4], a[2], a[5], b[2], b[5], c[2], c[5]]
            line = (f"{float(v[0]):11.4f}" + "".join(f"{float(x):12.4f}" for x in v[1:])
                    + f" {float(a[17]):13.8f} {float(a[18]):13.8f}")
            fo.write(line + (" " + notes[k] if notes[k] else "") + "\n")
    n3 = sum(1 for k, a in enumerate(s146)
             if float(a[2]) != 0 and float(cat["F213"][0][k][2]) != 0
             and float(cat["F087"][0][k][2]) != 0)
    print(f"make_master_matchup.py: {OUT}: {len(s146)} stars, {n3} measured in "
          f"all three filters")


if __name__ == "__main__":
    main()
