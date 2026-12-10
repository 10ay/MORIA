#!/usr/bin/env python
"""
Plot the color-magnitude diagrams of the MATCHUP files in this directory,
one figure each:

    cmd_F146-F213_F146.pdf    F146 - F213 vs F146
    cmd_F087-F146_F146.pdf    F087 - F146 vs F146
    cmd_F087-F213_F213.pdf    F087 - F213 vs F213

and the sky positions of the stars measured in all three filters:

    radec_3filters.pdf        RA, Dec (columns 18-19 of MATCHUP.F146.XYM.02,
                              matchup_radec.py) of the stars with a mag in
                              F146, F213 and F087

The MATCHUP.<F>.XYM.02 files have the same stars in the same order (F146 is
the master list), so a star is the same row in every file.  A magnitude of
0 means fewer than NFRAC% (01.XYM run_all.src) of the exposures of that
filter measured it; a star is plotted only if both of its filters measured
it.  A CMD whose MATCHUP files are not here is skipped.

--mark FILE.csv marks the stars of a match_candidates.py output
(<stem>_matched.csv) on every CMD and on the sky plot: the rows with
match = 1, one color and symbol per value of the label column
(--mark-label), and their IDs with --mark-ids.  A marked star that is not
measured in both filters of a CMD is left out of that CMD (and listed); on
the sky plot it is always drawn, at its MATCHUP position.

The color axis (x) of a CMD spans the full color range of its stars
(matplotlib's own limits) unless --xlim LO HI (all CMDs) or
--xlim-<blue>-<red> LO HI (that CMD only, e.g. --xlim-F146-F213) sets it;
the same for the magnitude axis (y) with --ylim and --ylim-<blue>-<red>
(the two limits in either order: bright is always up).

--mark-id ID [ID ...] marks only these stars (star_id column) of the --mark
file; the output names then end in _<ID>, e.g. cmd_F146-F213_F146_406668.pdf,
so the plots of the full list are not overwritten.

usage:
    python plot_cmds.py
    python plot_cmds.py --png          # PNG instead of PDF
    python plot_cmds.py --mark m13_sca02_candidates_radec_matched.csv
    python plot_cmds.py --mark m13_sca02_candidates_radec_matched.csv --mark-id 406668
    python plot_cmds.py --xlim -0.5 0.5                  # color axis of all CMDs
    python plot_cmds.py --xlim -0.5 0.5 --xlim-F087-F213 -0.8 0.6   # one CMD differs
    python plot_cmds.py --ylim -11.5 -6                 # magnitude axis of all CMDs
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea
from matplotlib.patches import FancyArrowPatch
import numpy as np

import smplotlib

# (blue, red, magnitude axis)
CMDS = (("F146", "F213", "F146"),
        ("F087", "F146", "F146"),
        ("F087", "F213", "F213"))
# marked stars: color and symbol per label, in the order the labels first
# appear in the --mark file
MARK_COLORS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300")
MARK_SYMBOLS = ("o", "s", "D", "^", "v", "P")


def read_mags(f):
    """mag (column 3) of every star line of MATCHUP.<f>.XYM.02, or None."""
    path = Path(f"MATCHUP.{f}.XYM.02")
    if not path.is_file():
        return None
    return np.array([float(s.split()[2]) for s in open(path)
                     if s.strip() and not s.startswith("#")])


def read_radec(path):
    """RA, Dec (columns 18-19) of every star line of a MATCHUP file, or None
    if it has no RA/Dec"""
    ra, dec = [], []
    for s in open(path):
        if not s.strip() or s.startswith("#"):
            continue
        c = s.split("#")[0].split()
        if len(c) < 19:
            return None
        ra.append(float(c[17]))
        dec.append(float(c[18]))
    return np.array(ra), np.array(dec)


def read_marks(path, label_col, id_col, only=None):
    """MATCHUP rows, labels and IDs of the matched stars of a
    match_candidates.py output (only the IDs in `only`, if given); checks
    the N-IDs against MATCHUP.F146"""
    allrows = list(csv.DictReader(open(path)))
    if only:
        byid = {r.get(id_col, ""): r for r in allrows}
        for i in only:
            if i not in byid:
                raise SystemExit(f"plot_cmds: no {id_col} {i} in {path}")
            if byid[i].get("match") != "1":
                raise SystemExit(f"plot_cmds: {id_col} {i} has no MATCHUP star "
                                 f"({byid[i].get('flag', 'no match')}, nearest "
                                 f"{byid[i].get('nid')} at {byid[i].get('sep_mas')} mas)")
        allrows = [byid[i] for i in only]
    rows = [r for r in allrows if r.get("match") == "1"]
    nids = [s.split()[11] for s in open("MATCHUP.F146.XYM.02")
            if s.strip() and not s.startswith("#")]
    for r in rows:
        if nids[int(r["row"])] != r["nid"]:
            raise SystemExit(f"plot_cmds: {path}: {r['nid']} is not on star line "
                             f"{r['row']} of MATCHUP.F146.XYM.02 (rerun "
                             f"match_candidates.py on these MATCHUP files)")
    return (np.array([int(r["row"]) for r in rows], dtype=int),
            [r.get(label_col, "") for r in rows], [r.get(id_col, "") for r in rows])


def draw_marks(ax, xs, ys, ok, marks, show_ids, size=55, edge="white"):
    """the marked stars (where ok) at xs, ys: color and symbol by label;
    the legend gives the count per label, or just the ID for a single star"""
    mrow, mlab, mid, labels = marks
    for k, lab in enumerate(labels):
        sel = ok & np.array([l == lab for l in mlab])
        if len(mrow) == 1:
            text = mid[0]
        else:
            text = f"{lab} ({sel.sum()})"
        ax.scatter(xs[sel], ys[sel], s=size,
                   marker=MARK_SYMBOLS[k % len(MARK_SYMBOLS)],
                   color=MARK_COLORS[k % len(MARK_COLORS)],
                   edgecolors=edge, linewidths=0.8, zorder=3, label=text)
    if show_ids:
        for x_, y_, i, o in zip(xs, ys, mid, ok):
            if o:
                ax.annotate(i, (x_, y_), xytext=(7, 5), textcoords="offset points",
                            fontsize=7, zorder=4)
    ax.legend(loc="upper left", fontsize=9, frameon=False, framealpha=0.85)


def compass(ax, loc="upper right", length=19):
    """N and E arrows (length in points), for axes with RA increasing to the
    left and Dec up"""
    L, gap = length, 3                         # arrow length, label gap (points)
    da = DrawingArea(L + 18, L + 18)
    x0, y0 = L + 14, 4                         # corner of the two arrows
    for (dx, dy), (gx, gy), lab, ha, va in (((0, L), (0, gap), "N", "center", "bottom"),
                                            ((-L, 0), (-gap, 0), "E", "right", "center")):
        da.add_artist(FancyArrowPatch((x0, y0), (x0 + dx, y0 + dy), arrowstyle="-|>",
                                      mutation_scale=10, lw=1.3, color="black",
                                      shrinkA=0, shrinkB=0))
        da.add_artist(plt.Text(x0 + dx + gx, y0 + dy + gy, lab, ha=ha, va=va,
                               fontsize=10))
    box = AnchoredOffsetbox(loc=loc, child=da, pad=0.3, borderpad=0.6, frameon=False)
    box.patch.set(facecolor="white", alpha=0.85, edgecolor="0.6", lw=0.6)
    ax.add_artist(box)


def plot_radec(mags, out, marks=None, show_ids=False):
    """RA, Dec of the stars measured (mag != 0) in all three filters, and
    the marked stars"""
    if any(m is None for m in mags.values()):
        print(f"plot_cmds: not all three MATCHUP files here; {out} not made")
        return
    radec = read_radec("MATCHUP.F146.XYM.02")
    if radec is None:
        print(f"plot_cmds: MATCHUP.F146.XYM.02 has no RA/Dec (columns 18-19, "
              f"matchup_radec.py); {out} not made")
        return
    ra, dec = radec
    good = np.all([m != 0 for m in mags.values()], axis=0)
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(ra[good], dec[good], s=1, c="k", lw=0, alpha=0.5)
    if marks is not None:
        mrow = marks[0]
        draw_marks(ax, ra[mrow], dec[mrow], np.ones(len(mrow), bool), marks,
                   show_ids, size=90, edge="black")
    # east to the left, and 1 deg of RA as wide as cos(Dec) deg of Dec
    ax.invert_xaxis()
    ax.set_aspect(1 / np.cos(np.radians(np.median(dec[good]))))
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.xaxis.set_major_locator(plt.MaxNLocator(5))
    ax.set_xlabel("RA (deg)")
    ax.set_ylabel("Dec (deg)")
    ax.set_title(f"{good.sum()} stars", fontsize=11)
    compass(ax)
    fig.savefig(out, dpi=600, bbox_inches="tight")
    plt.close(fig)
    print(f"plot_cmds: {out}  ({good.sum()} stars)")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--png", action="store_true", help="save PNG instead of PDF")
    p.add_argument("--mark", help="match_candidates.py output (*_matched.csv) "
                                  "whose matched stars are marked")
    p.add_argument("--mark-id", nargs="+", metavar="ID",
                   help="mark only these stars (star_id) of the --mark file")
    p.add_argument("--mark-label", default="label",
                   help="column that sets the color/symbol of a marked star "
                        "(default label)")
    p.add_argument("--mark-ids", action="store_true",
                   help="write the ID (star_id column) next to each marked star")
    p.add_argument("--xlim", nargs=2, type=float, metavar=("LO", "HI"),
                   help="color-axis limits of every CMD (default: matplotlib's, "
                        "from the full color range of the stars)")
    p.add_argument("--ylim", nargs=2, type=float, metavar=("LO", "HI"),
                   help="magnitude-axis limits of every CMD, either order; "
                        "bright is always up (default: all the stars)")
    for blue, red, _ in CMDS:
        p.add_argument(f"--xlim-{blue}-{red}", nargs=2, type=float,
                       metavar=("LO", "HI"),
                       help=f"color-axis limits of the {blue} - {red} CMD only "
                            f"(overrides --xlim)")
        p.add_argument(f"--ylim-{blue}-{red}", nargs=2, type=float,
                       metavar=("LO", "HI"),
                       help=f"magnitude-axis limits of the {blue} - {red} CMD only "
                            f"(overrides --ylim)")
    a = p.parse_args()
    if a.mark_id and not a.mark:
        p.error("--mark-id needs --mark FILE.csv")
    ext = "png" if a.png else "pdf"
    suffix = "_" + "_".join(a.mark_id) if a.mark_id else ""

    mags = {f: read_mags(f) for f in ("F146", "F213", "F087")}
    n = {len(m) for m in mags.values() if m is not None}
    if len(n) > 1:
        raise SystemExit("plot_cmds: the MATCHUP files have different numbers of "
                         "star lines: " + ", ".join(f"{f} {len(m)}" for f, m in mags.items()
                                                    if m is not None))
    marks = None
    if a.mark:
        mrow, mlab, mid = read_marks(a.mark, a.mark_label, "star_id", a.mark_id)
        marks = (mrow, mlab, mid, list(dict.fromkeys(mlab)))
        print(f"plot_cmds: {len(mrow)} matched star{'s' * (len(mrow) != 1)} of "
              f"{a.mark} marked ({', '.join(marks[3])})")

    for blue, red, ymag in CMDS:
        if mags[blue] is None or mags[red] is None:
            print(f"plot_cmds: no MATCHUP.{blue} or MATCHUP.{red}; {blue} - {red} skipped")
            continue
        good = (mags[blue] != 0) & (mags[red] != 0)
        col = mags[blue][good] - mags[red][good]
        mag = mags[ymag][good]

        fig, ax = plt.subplots(figsize=(6, 7))
        ax.scatter(col, mag, s=1, c="k", lw=0, alpha=0.5)
        if marks is not None:
            ok = (mags[blue][mrow] != 0) & (mags[red][mrow] != 0)
            if (~ok).any():
                print(f"plot_cmds: {blue} - {red}: not measured in both, not marked: "
                      + " ".join(i for i, o in zip(mid, ok) if not o))
            draw_marks(ax, mags[blue][mrow] - mags[red][mrow], mags[ymag][mrow], ok,
                       marks, a.mark_ids)
        xlim = getattr(a, f"xlim_{blue}_{red}") or a.xlim
        if xlim:
            ax.set_xlim(*xlim)
        ax.invert_yaxis()
        ylim = getattr(a, f"ylim_{blue}_{red}") or a.ylim
        if ylim:
            ax.set_ylim(max(ylim), min(ylim))     # bright (more negative) up
        ax.set_xlabel(f"{blue} - {red}")
        ax.set_ylabel(f"{ymag} (instrumental)")
        ax.set_title(f"{good.sum()} stars", fontsize=11)
        out = f"cmd_{blue}-{red}_{ymag}{suffix}.{ext}"
        fig.savefig(out, dpi=600, bbox_inches="tight")
        plt.close(fig)
        print(f"plot_cmds: {out}  ({good.sum()} stars)")

    plot_radec(mags, f"radec_3filters{suffix}.{ext}", marks, a.mark_ids)


if __name__ == "__main__":
    main()
