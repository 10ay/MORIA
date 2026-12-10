#!/usr/bin/env python
"""
Diagnostic plots from an xym2bar MATCHUP.XYMEEE file.

Usage:
    python plots.py                      # reads MATCHUP.XYMEEE
    python plots.py MATCHUP_XYMEEE_2     # reads another collated list

Each plot is saved as a PNG named after the input file, e.g.
    MATCHUP.XYMEEE_msig_vs_mbar.png
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np

import smplotlib

POINT_COLOR = "#2a78d6"
MEDIAN_COLOR = "black"
BIN_WIDTH = 0.5      # mag, for the running median (the black trend line)
MIN_PER_BIN = 20     # skip sparsely populated magnitude bins
LF_BIN_SIZE = 0.3    # mag, default luminosity function bin


def read_matchup(filename):
    """Read the numeric columns of a MATCHUP.XYMEEE file into a dict."""
    names = ["xbar", "ybar", "mbar", "xsig", "ysig", "msig", "qbar",
             "nf", "ng", "nm", "nmin"]
    data = np.genfromtxt(filename, comments="#", usecols=range(len(names)))
    cat = {name: data[:, i] for i, name in enumerate(names)}

    # xym2bar writes sig = 9 and mbar = 0 for stars it could not average
    good = (cat["mbar"] != 0) & (cat["xsig"] < 9) & (cat["ysig"] < 9) \
        & (cat["msig"] < 9)
    print(f"{filename}: {len(good)} stars read, {good.sum()} with valid "
          f"averages")
    return {name: values[good] for name, values in cat.items()}


def running_median(x, y, width=BIN_WIDTH):
    """Median of y in bins of x; returns bin centers and medians."""
    edges = np.arange(np.floor(x.min()), np.ceil(x.max()) + width, width)
    centers, medians = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        in_bin = (x >= lo) & (x < hi)
        if in_bin.sum() >= MIN_PER_BIN:
            centers.append(0.5 * (lo + hi))
            medians.append(np.median(y[in_bin]))
    return np.array(centers), np.array(medians)


def plot_vs_mag(cat, y, ylabel, title, outfile, log=False, ymax=0.15):
    """Scatter of a per-star quantity against mbar, with the running median
    as a black line.

    ymax, if given, sets the upper y-axis limit; the lower limit is unchanged.
    """
    mag = cat["mbar"]
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.scatter(mag, y, s=6, color=POINT_COLOR, alpha=0.5, linewidths=0,
               rasterized=True, label=f"stars (N = {len(mag)})")
    centers, medians = running_median(mag, y)
    ax.plot(centers, medians, color=MEDIAN_COLOR, lw=2,
            label=f"median in {BIN_WIDTH} mag bins")

    if log:
        positive = y[y > 0]
        ax.set_yscale("log")
        ax.set_ylim(max(positive.min(), 1e-4), positive.max() * 1.3)
        # label 1, 2, 5 in every decade so narrow ranges still get ticks
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    if ymax is not None:
        ax.set_ylim(top=ymax)
    ax.set_xlabel("mbar (instrumental mag)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, pad=34)
    ax.grid(True, which="major", color="0.85", lw=0.6)
    ax.set_axisbelow(True)
    #for side in ("top", "right"):
    #    ax.spines[side].set_visible(False)
    #legend = ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.99),
    #                   ncol=2, frameon=False)
    #legend.legend_handles[0].set_sizes([30])
    #legend.legend_handles[0].set_alpha(1)

    fig.tight_layout()
    fig.savefig(outfile, dpi=350)
    plt.close(fig)
    print(f"  wrote {outfile}")


def plot_luminosity_function(cat, title, outfile, bin_size=LF_BIN_SIZE,
                             log=True):
    """Histogram of the number of stars per bin_size (mag) bin of mbar."""
    mag = cat["mbar"]
    # edges on multiples of bin_size so bins line up between catalogs
    edges = np.arange(np.floor(mag.min() / bin_size),
                      np.ceil(mag.max() / bin_size) + 1) * bin_size
    fig, ax = plt.subplots(figsize=(8, 5.5))
    counts, _, _ = ax.hist(mag, bins=edges, histtype="stepfilled",
                           color=POINT_COLOR, alpha=0.35,
                           edgecolor=POINT_COLOR,
                           label=f"stars (N = {len(mag)})")
    ax.stairs(counts, edges, color=POINT_COLOR, lw=1.2)
    peak = 0.5 * (edges[counts.argmax()] + edges[counts.argmax() + 1])
    #ax.axvline(peak, color=MEDIAN_COLOR, lw=1, ls="--",
    #           label=f"peak at mbar = {peak:.2f}")

    if log:
        ax.set_yscale("log")
        ax.set_ylim(0.7, counts.max() * 1.5)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel("mbar (instrumental mag)")
    ax.set_ylabel(f"N Stars")
    ax.set_title(title, pad=34)
    ax.grid(True, which="major", color="0.85", lw=0.6)
    ax.set_axisbelow(True)
    #for side in ("top", "right"):
    #    ax.spines[side].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.99), ncol=2,
              frameon=False)

    fig.tight_layout()
    fig.savefig(outfile, dpi=150)
    plt.close(fig)
    print(f"  wrote {outfile}")


def main():
    filename = sys.argv[1] if len(sys.argv) > 1 else "MATCHUP.XYMEEE"
    cat = read_matchup(filename)

    plot_luminosity_function(cat, f"Luminosity function",
                             f"{filename}_LF.png")

    plot_vs_mag(cat, cat["msig"], r"$\sigma_m$ [mag]",
                f"Photometric RMS scatter",
                f"{filename}_msig_vs_mbar.png")
    plot_vs_mag(cat, cat["xsig"], r"$\sigma_x$ [pix]",
                f"Astrometric RMS scatter",
                f"{filename}_xsig_vs_mbar.png")
    plot_vs_mag(cat, cat["ysig"], r"$\sigma_y$ [pix]",
                f"Astrometric RMS scatter",
                f"{filename}_ysig_vs_mbar.png")
    plot_vs_mag(cat, np.hypot(cat["xsig"], cat["ysig"]),
                r"$\sqrt{\sigma_x^2 + \sigma_y^2}$ [pix]",
                f"2-D astrometric RMS scatter",
                f"{filename}_dsig_vs_mbar.png")


if __name__ == "__main__":
    main()
