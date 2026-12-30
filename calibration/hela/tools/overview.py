"""Draw four matched assays from the saved replay. Requires Matplotlib only."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

BASE = Path(__file__).resolve().parents[1]
INK = "#142f38"
GREY = "#52666c"
RUST = "#ae581b"
SEA = "#00786a"
GRID = "#d7dfdb"
BG = "#fffefa"
COLORS = {"observed": INK, "study": RUST, "shared": SEA}
MARKERS = {"observed": "o", "study": "s", "shared": "D"}


def read(path):
    with (BASE / path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main():
    rows = read("scorecard/paired_points.csv")
    floor = next(r for r in read("outputs/count_bound/interval.csv") if r["law"] == "stain")

    def data(k, series=None):
        return [r for r in rows if r["key"] == k and (not series or r["series"] == series)]

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "axes.labelcolor": GREY,
            "axes.facecolor": BG,
            "figure.facecolor": BG,
        }
    )
    fig = plt.figure(figsize=(14, 10.6), dpi=132)
    t = fig.text

    def rule(y):
        fig.add_artist(Line2D([0.045, 0.955], [y, y], transform=fig.transFigure, color=GRID, lw=1))

    t(0.045, 0.948, "HeLa across four experiments", size=26, family="DejaVu Serif")
    t(
        0.045,
        0.912,
        "Study-specific simulations and one shared cell use the same observed values in each panel.",
        size=12,
        color=GREY,
    )
    for x, k, name in (
        (0.54, "observed", "Measured"),
        (0.665, "study", "Study model"),
        (0.811, "shared", "Shared cell"),
    ):
        fig.add_artist(
            Line2D(
                [x], [0.958], marker=MARKERS[k], color=COLORS[k], ms=7, transform=fig.transFigure
            )
        )
        t(x + 0.014, 0.958, name, va="center", size=11)
    rule(0.889)
    rule(0.485)
    rule(0.085)

    def panel(left, top, letter, title, protocol):
        t(left, top, letter, weight="bold", color=SEA, size=14)
        t(left + 0.027, top, title, weight="bold", size=14)
        t(left, top - 0.028, protocol, size=10.5, color=GREY)
        ax = fig.add_axes([left + 0.046, top - 0.28, 0.378, 0.222])
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color=GRID, lw=0.85)
        ax.tick_params(length=0, pad=6, labelsize=10)
        ax.set_axisbelow(True)
        return ax

    def plot(ax, z, scale=1.0, dots=False):
        for k, offset in (("study", -0.15), ("shared", 0.15), ("observed", 0.0)):
            x = [j + offset if dots else float(r["x"]) for j, r in enumerate(z)]
            y = [float(r[k]) / scale for r in z]
            c = COLORS[k]
            ax.plot(
                x,
                y,
                ls="none" if dots else {"study": "--", "shared": "-", "observed": ":"}[k],
                lw=1.4 if k == "observed" else 2.1,
                color=c,
                marker=MARKERS[k],
                ms=(7.4 if dots else 5.6),
                mec=BG,
                mew=0.8,
                zorder=3 if k == "observed" else 2,
            )
            if dots and k == "observed":
                ax.errorbar(
                    x,
                    y,
                    yerr=[float(r["halfwidth"]) / scale for r in z],
                    fmt="none",
                    color=INK,
                    capsize=3,
                    zorder=2,
                )
            if not dots and k == "observed" and not z[0]["use"] == "True":
                ax.scatter(x[0], y[0], s=37, facecolor=BG, edgecolor=INK, lw=1.3, zorder=6)

    def note(left, top, a, b):
        t(left, top - 0.327, a, size=10.8, weight="bold")
        t(left, top - 0.349, b, size=10.3, color=GREY)

    x, y = 0.045, 0.848
    ax = panel(
        x,
        y,
        "A",
        "Asn tRNA after a free-base pulse",
        "Zhang S2D   /   10 nM queuine   /   fraction modified",
    )
    z = data("asn_low")
    plot(ax, z)
    ax.set(
        xlim=(-0.35, 16.35),
        ylim=(-0.025, 1.04),
        xticks=[0, 2, 4, 6, 8, 12, 16],
        yticks=[0, 0.25, 0.5, 0.75, 1],
    )
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xticklabels(["0", "2", "4", "6", "8", "12", "16 h"])
    v = next(r for r in z if r["x"] == "4")
    note(
        x,
        y,
        f"At 4 h the shared cell reaches {float(v['shared']):.0%}, versus {float(v['observed']):.0%} measured.",
        "Late agreement hides the missed transition between 3 and 4 h.",
    )
    x = 0.535
    ax = panel(
        x,
        y,
        "B",
        "Nucleoside salvage in QNG1 knockout",
        "Hung 4I   /   250 nM queuosine (Q)   /   pmol per well at 24 h",
    )
    z = data("salvage_ko")
    plot(ax, z, dots=True)
    ax.set(xlim=(-0.47, 2.47), ylim=(0, 410), xticks=(0, 1, 2), yticks=(0, 100, 200, 300, 400))
    ax.set_xticklabels([r["label"] for r in z])
    note(
        x,
        y,
        f"Q-5′MP reaches {float(z[-1]['study']):.0f} pmol after calibration, versus {float(z[-1]['observed']):.0f} measured.",
        "The knockout informed phosphorylation and effective cell count.",
    )
    x, y = 0.045, 0.449
    ax = panel(
        x,
        y,
        "C",
        "Glucose and viable-cell expansion",
        "Singh 4A   /   glucose renewed every 16 h   /   72 h count fold",
    )
    z = data("singh_fold")
    plot(ax, z, dots=True)
    ax.set(xlim=(-0.47, 2.47), ylim=(0, 7), xticks=(0, 1, 2), yticks=(0, 2, 4, 6))
    ax.set_xticklabels([r["label"] for r in z])
    note(
        x,
        y,
        "The shared cell separates the 5 and 25 mM responses.",
        "It still underestimates expansion at 25 mM glucose.",
    )
    x = 0.535
    ax = panel(
        x,
        y,
        "D",
        "Late decline in the low-glucose culture",
        "CCL-2 Fig. 1   /   5.55 mM glucose   /   thousand cells per mL",
    )
    z = data("viable_counts", "5.55 mM")
    plot(ax, z, scale=1000)
    ax.set(xlim=(21, 99), ylim=(0, 480), xticks=(24, 48, 72, 96), yticks=(0, 100, 200, 300, 400))
    ax.set_xticklabels(["24", "48", "72", "96 h"])
    low = float(floor["minimum_count"]) / 1000
    ax.plot([86, 98], [low, low], color=GREY, lw=1.2, ls="--")
    ax.text(
        84.5,
        low,
        "Minimum count",
        va="center",
        ha="right",
        fontsize=9.7,
        color=GREY,
        backgroundcolor=BG,
    )
    note(
        x,
        y,
        f"From the 72 h count, even maximal loss leaves {low:.0f} thousand.",
        "Both models miss the decline if counting efficiency is unchanged.",
    )
    t(
        0.045,
        0.052,
        "Hollow marks are measured starting values. Lines join sampled times. Whiskers show reading ranges, smaller than some marks.",
        size=10.4,
        color=GREY,
    )
    t(
        0.045,
        0.026,
        "All four comparisons are retrospective. The study model varies by experiment. The shared parameters stay fixed across protocols.",
        size=10.4,
        color=GREY,
    )
    fig.savefig(BASE / "overview.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
