#!/usr/bin/env python
"""Make a corner plot from a columnar text data file (e.g. an MCMC chain).

Column names are taken from a header line (commented with '#' or not); any
columns without a name become col<N>. By default the script skips constant
columns, 0/1 flag columns, and columns that look like likelihood/probability
values, and reports what it skipped.

Examples
--------
    python plot_corners.py mcmc_chain.dat
    python plot_corners.py mcmc_chain.dat --burn 0.2 --mark-max prob
    python plot_corners.py mcmc_chain.dat --columns A3em4 n p
    python plot_corners.py chain.txt --style nonbinary --best x1=-0.22 y1=-0.56
"""
import argparse
import os
import re
import sys

import corner
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import smplotlib #S. Terry preferred plotting style
from matplotlib.colors import LinearSegmentedColormap

# the green line: the best fit (--best)
BEST_COLOR = "#2ca02c"
# --style nonbinary: dark gray, purple, yellow, white (non-binary flag colours),
# with yellow contours and purple histograms
NONBINARY_CMAP = LinearSegmentedColormap.from_list("nonbinary", ["#2c2c2c", "#9c59d1", "#e9ce18", "#ffffff"])
NONBINARY_FILL = "#9c59d1"
NONBINARY_CONTOUR = "#e9ce18"

# Column names treated as likelihood-type values and skipped by default.
LIKELIHOOD_NAMES = re.compile(
    r"^(ln|log)?_?(prob|post|posterior|like|likelihood|l)$|^chi2$|^weights?$",
    re.IGNORECASE)


def is_number(token):
    try:
        float(token.replace("D", "E").replace("d", "e"))
        return True
    except ValueError:
        return False


def read_table(path):
    """Return (names, data) from a whitespace- or comma-delimited text file."""
    header = None
    rows = []
    ncol = None
    with open(path) as f:
        for line in f:
            stripped = line.strip()
            if not stripped:
                continue
            is_comment = stripped.startswith("#")
            body = stripped.lstrip("#").strip()
            tokens = body.replace(",", " ").split()
            if not tokens:
                continue
            if not is_comment and all(is_number(t) for t in tokens):
                if ncol is None:
                    ncol = len(tokens)
                if len(tokens) == ncol:
                    rows.append(tokens)
            elif not rows and not any(is_number(t) for t in tokens):
                # Last all-text line before the data is the header.
                header = tokens

    if not rows:
        sys.exit(f"No numeric data rows found in {path}")

    data = np.array(rows, dtype=str)
    data = np.char.replace(np.char.replace(data, "D", "E"), "d", "e")
    data = data.astype(float)

    names = list(header or [])[:ncol]
    names += [f"col{i}" for i in range(len(names), ncol)]
    return names, data


def resolve(selectors, names):
    """Map column names or integer indices to column indices."""
    idx = []
    for s in selectors:
        if s in names:
            idx.append(names.index(s))
        elif s.lstrip("-").isdigit() and -len(names) <= int(s) < len(names):
            idx.append(int(s) % len(names))
        else:
            sys.exit(f"Unknown column '{s}'. Available: {', '.join(names)}")
    return idx


def auto_columns(names, data):
    keep, skipped = [], []
    for i, name in enumerate(names):
        col = data[:, i]
        if np.ptp(col) == 0:
            skipped.append(f"{name} (constant)")
        elif np.all(np.isin(col, (0, 1))):
            skipped.append(f"{name} (0/1 flag)")
        elif LIKELIHOOD_NAMES.match(name):
            skipped.append(f"{name} (likelihood-type)")
        else:
            keep.append(i)
    return keep, skipped


def sigma_levels(h, fractions=(0.393, 0.865)):
    """The densities of a 2D histogram that enclose 1 and 2 sigma of a 2D Gaussian."""
    flat = np.sort(h.ravel())[::-1]
    enclosed = np.cumsum(flat) / flat.sum()
    return sorted(set(flat[np.searchsorted(enclosed, f)] for f in fractions))


def nonbinary_corner(samples, labels, bins, truths):
    """
    A corner plot in the non-binary colours: filled histograms on the diagonal,
    the density of the points in the other panels (dark gray, purple, yellow,
    white) with contours at 1 and 2 sigma, and the best fit (truths) in green.
    The title of each column is its median with the 16% and 84% values.
    """
    n = samples.shape[1]
    fig, axes = plt.subplots(n, n, figsize=(3.2 * n, 3.2 * n))
    ranges = [np.percentile(samples[:, i], [0.5, 99.5]) for i in range(n)]
    for i in range(n):
        for j in range(n):
            ax = axes[i, j] if n > 1 else axes
            if j > i:
                ax.axis("off")
                continue
            if i == j:
                ax.hist(samples[:, i], bins=bins, range=ranges[i], color=NONBINARY_FILL,
                        edgecolor="black", histtype="stepfilled", lw=1.2)
                ax.set_yticks([])
                low, median, high = np.percentile(samples[:, i], [16, 50, 84])
                ax.set_title(f"{labels[i]} = ${median:.3g}^{{+{high - median:.2g}}}_{{-{median - low:.2g}}}$",
                             fontsize=16)
                if truths is not None and truths[i] is not None:
                    ax.axvline(truths[i], color=BEST_COLOR, lw=2)
            else:
                h, xe, ye = np.histogram2d(samples[:, j], samples[:, i], bins=bins, range=[ranges[j], ranges[i]])
                h = h / h.max()
                ax.imshow(h.T, origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], aspect="auto",
                          cmap=NONBINARY_CMAP, vmin=0, vmax=1)
                ax.contour((xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, h.T, levels=sigma_levels(h),
                           colors=NONBINARY_CONTOUR, linewidths=1.3)
                if truths is not None and truths[j] is not None:
                    ax.axvline(truths[j], color=BEST_COLOR, lw=1.6)
                if truths is not None and truths[i] is not None:
                    ax.axhline(truths[i], color=BEST_COLOR, lw=1.6)
                if truths is not None and truths[i] is not None and truths[j] is not None:
                    ax.plot(truths[j], truths[i], "s", color=BEST_COLOR, ms=5)
            ax.grid(True, ls="--", lw=0.4, alpha=0.5)
            ax.tick_params(labelsize=12)
            if i < n - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel(labels[j], fontsize=18)
            if j > 0:
                ax.set_yticklabels([])
            elif i > 0:
                ax.set_ylabel(labels[i], fontsize=18)
    fig.subplots_adjust(wspace=0.05, hspace=0.05)
    return fig


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("datafile", help="input text data file")
    p.add_argument("--columns", nargs="+",
                   help="columns to plot, by name or index (overrides auto-selection)")
    p.add_argument("--exclude", nargs="+", default=[],
                   help="columns to leave out, by name or index")
    p.add_argument("--labels", nargs="+",
                   help="axis labels for the plotted columns, in order")
    p.add_argument("--burn", type=float, default=0,
                   help="burn-in to discard: fraction (<1) or number of rows (default 0)")
    p.add_argument("--thin", type=int, default=1, help="keep every Nth row (default 1)")
    p.add_argument("--mark-max", metavar="COL",
                   help="mark the row with the maximum value of COL (e.g. prob)")
    p.add_argument("--bins", type=int, default=40, help="histogram bins (default 40)")
    p.add_argument("--style", choices=["default", "nonbinary"], default="default",
                   help="default (corner) or nonbinary (dark gray, purple, yellow, white)")
    p.add_argument("--best", nargs="+", default=[], metavar="NAME=VALUE",
                   help="the best fit, drawn as green lines, like x1=-0.22 y1=-0.56")
    p.add_argument("--dpi", type=int, default=150, help="PNG resolution (default 150)")
    args = p.parse_args()

    names, data = read_table(args.datafile)
    print(f"Read {data.shape[0]} rows x {data.shape[1]} columns: {', '.join(names)}")

    nburn = int(args.burn * len(data)) if args.burn < 1 else int(args.burn)
    data = data[nburn::args.thin]
    if nburn or args.thin > 1:
        print(f"Using {len(data)} rows after burn-in={nburn}, thin={args.thin}")

    if args.columns:
        cols = resolve(args.columns, names)
    else:
        cols, skipped = auto_columns(names, data)
        if skipped:
            print("Skipped: " + ", ".join(skipped))
    excluded = set(resolve(args.exclude, names))
    cols = [c for c in cols if c not in excluded]
    if not cols:
        sys.exit("No columns left to plot.")

    labels = args.labels or [names[c] for c in cols]
    if len(labels) != len(cols):
        sys.exit(f"--labels gave {len(labels)} labels for {len(cols)} columns")
    print(f"Plotting: {', '.join(names[c] for c in cols)}")

    truths = None
    if args.best:
        best = dict(item.split("=") for item in args.best)
        truths = [float(best[names[c]]) if names[c] in best else None for c in cols]
    elif args.mark_max:
        best = data[np.argmax(data[:, resolve([args.mark_max], names)[0]])]
        truths = best[cols]
        print("Max-" + args.mark_max + " row: "
              + ", ".join(f"{names[c]}={best[c]:.6g}" for c in cols))

    if args.style == "nonbinary":
        fig = nonbinary_corner(data[:, cols], labels, args.bins, truths)
        output = os.path.splitext(args.datafile)[0] + "_corner.png"
        fig.savefig(output, dpi=args.dpi, bbox_inches="tight")
        fig.savefig(os.path.splitext(args.datafile)[0] + "_corner.pdf", bbox_inches="tight")
        plt.close(fig)
        print(f"Saved {output}")
        return

    # Thicker lines to go with the large fonts.
    style = {"lines.linewidth": 2.0, "patch.linewidth": 2.0, "axes.linewidth": 1.5,
             "xtick.major.width": 1.5, "ytick.major.width": 1.5,
             "xtick.major.size": 6, "ytick.major.size": 6}
    with plt.rc_context(style):
        fig = corner.corner(
            data[:, cols],
            labels=labels,
            bins=args.bins,
            quantiles=[0.16, 0.5, 0.84],
            show_titles=True,
            title_fmt=".3g",
            title_kwargs={"fontsize": 22},
            label_kwargs={"fontsize": 26},
            labelpad=0.05,
            max_n_ticks=4,
            truths=truths,
            truth_color=BEST_COLOR if args.best else "tab:red",
            smooth=1.0,
            plot_datapoints=False,
            fill_contours=True,
            levels=(0.393, 0.865, 0.989),  # 1, 2, 3 sigma in 2D
        )
    for ax in fig.axes:
        ax.tick_params(labelsize=20)
    # Bigger panels to match the fonts, with room above each for its title.
    fig.set_size_inches(1.4 * fig.get_size_inches())
    fig.subplots_adjust(wspace=0.06, hspace=0.11)

    output = os.path.splitext(args.datafile)[0] + "_corner.png"
    fig.savefig(output, dpi=args.dpi, bbox_inches="tight")
    output_pdf = os.path.splitext(args.datafile)[0] + "_corner.pdf"
    fig.savefig(output_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {output}")


if __name__ == "__main__":
    main()
