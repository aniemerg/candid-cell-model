"""Regenerate local comparisons from saved output with NumPy and Matplotlib."""

import csv
import gzip
from collections import defaultdict
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

INK = "#142d44"
MUTED = "#465f72"
GRID = "#dbe4e8"
BLUE = "#23639b"
TEAL = "#078578"
ORANGE = "#bf4e2b"
PURPLE = "#8057a5"
PAPER = "#ffffff"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "figure.facecolor": PAPER,
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": GRID,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "xtick.major.pad": 6,
        "ytick.major.pad": 5,
        "font.size": 10,
        "axes.labelsize": 10,
        "axes.labelpad": 6,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "legend.handlelength": 2.0,
        "legend.columnspacing": 1.4,
        "lines.linewidth": 2.2,
        "lines.solid_capstyle": "round",
    }
)


def table(out, name):
    path = out / name
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle)


def groups(out, name, keys, cols):
    data = defaultdict(list)
    for row in table(out, name):
        key = tuple(row[k] for k in keys)
        data[key].append(tuple(float(row[col]) for col in cols))
    return {k: dict(zip(cols, np.array(v).T)) for k, v in data.items()}


def frame(title, subtitle, number):
    f, ax = plt.subplots(2, 2, figsize=(12.6, 8.2))
    f.subplots_adjust(left=0.084, right=0.966, top=0.80, bottom=0.142, wspace=0.245, hspace=0.55)
    f.text(
        0.04,
        0.95,
        f"HELA    /    QTRT1 + QTRT2      •      {number}",
        color=TEAL,
        fontsize=9,
        weight="bold",
    )
    f.text(0.04, 0.905, title, fontsize=19.4, weight="bold")
    f.text(0.04, 0.867, subtitle, fontsize=11, color=MUTED)
    for x in ax.flat:
        x.set_axisbelow(True)
        x.grid(axis="y", color=GRID, lw=0.75)
    return f, ax.flat


def panel(ax, letter, title, ylabel):
    ax.set_title(
        letter + "    " + title, loc="left", color=INK, fontsize=12.5, pad=11, weight="bold"
    )
    ax.set_ylabel(ylabel)


def finish(f, path, first, second):
    f.add_artist(Line2D([0.04, 0.966], [0.076, 0.076], transform=f.transFigure, color=GRID, lw=1.0))
    f.text(0.04, 0.048, first, color=INK, fontsize=9.4)
    f.text(0.04, 0.022, second, color=MUTED, fontsize=9.2)
    f.savefig(path, dpi=170, metadata={"Software": "HeLa QTRT comparison"})
    plt.close(f)


def percent(ax):
    ax.set_ylim(-3, 104)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))


def pulse(out):
    data = groups(
        out,
        "pulse.csv.gz",
        ["variant", "decoding", "arm"],
        ["dose_h", "fraction_Asn", "tgt_u", "catalytic_tgt_u", "formed_residues"],
    )
    obs = [
        r
        for r in table(out, "observations.csv")
        if r["variant"] == "direct" and r["key"] == "asn_low"
    ]
    direct, fold, empty = (data[v, "sensitive", "intact"] for v in ("direct", "fold", "empty"))
    t = direct["dose_h"]
    a4 = int(np.flatnonzero(t == 4)[0])
    d4, f4 = (100 * v["fraction_Asn"][a4] for v in (direct, fold))
    measured = next(100 * float(r["observed"]) for r in obs if float(r["time_h"]) == 4)
    f, (a, b, c, d) = frame(
        "QTRT1 folding barely changes the four-hour Asn shortfall",
        "10 nM queuine added to 250,000 HeLa cells in 2 mL. The assumed folding rate is 6 per hour, a mean wait of 10 minutes.",
        "01     PULSE",
    )
    for x in (a, b, c, d):
        x.set_xlim(0, 16)
        x.set_xticks(np.arange(0, 17, 2))
        x.set_xlabel("Hours after dose")
    panel(a, "A", "Observed and simulated Asn modification", "Modified Asn tRNA")
    percent(a)
    a.plot(t, 100 * fold["fraction_Asn"], color=TEAL, lw=4, label="Folding")
    a.plot(t, 100 * direct["fraction_Asn"], color=INK, ls=(0, (4, 3)), lw=1.65, label="Direct")
    a.scatter(
        [float(r["time_h"]) for r in obs],
        [100 * float(r["observed"]) for r in obs],
        color=ORANGE,
        edgecolor=PAPER,
        lw=1,
        s=46,
        zorder=4,
        clip_on=False,
        label="HeLa",
    )
    a.vlines(4, f4, measured, lw=1.1, linestyles="dotted", color=MUTED)
    a.text(
        6.8,
        53,
        f"At 4 h    {measured:.2f}% observed\n             {d4:.2f}% direct\n             {f4:.2f}% folding",
        color=INK,
        fontsize=10,
        linespacing=1.5,
        va="center",
    )
    a.legend(ncol=3, loc="lower right", borderaxespad=0.3)
    panel(b, "B", "Change from direct delivery", "Asn difference (points)")
    for g, name, col, ls in [
        (fold, "Balanced start", TEAL, "-"),
        (empty, "All mature at dose", PURPLE, "--"),
    ]:
        delta = 100 * (g["fraction_Asn"] - direct["fraction_Asn"])
        b.plot(t, delta, color=col, ls=ls, label=name)
    b.axhline(0, lw=0.8, c=MUTED)
    b.scatter([4], [f4 - d4], color=TEAL, s=38, edgecolor=PAPER, zorder=4)
    b.annotate(
        f"{f4 - d4:.3f} points at 4 h",
        xy=(4, f4 - d4),
        xytext=(8.3, -0.05),
        fontsize=10,
        arrowprops={"arrowstyle": "-", "color": MUTED},
        color=INK,
    )
    b.set_ylim(-0.101, 0.008)
    b.set_yticks([-0.1, -0.08, -0.06, -0.04, -0.02, 0])
    b.legend(loc="lower right")
    panel(c, "C", "Catalytically available TGT with folding", "Active complex (U per cell)")
    for arm, name, col, ls in [
        ("intact", "Intact", TEAL, "-"),
        ("stop_loading", "Stop loading", BLUE, "--"),
        ("disable_catalysis", "Disable catalysis", ORANGE, "-"),
    ]:
        c.plot(t, data["fold", "sensitive", arm]["catalytic_tgt_u"], color=col, ls=ls, label=name)
    c.set_ylim(-0.006, 0.12)
    c.set_yticks([0, 0.025, 0.05, 0.075, 0.1])
    c.legend(loc="center left", bbox_to_anchor=(0.0, 0.36))
    c.text(15.8, 0.011, "Protein remains present", ha="right", color=ORANGE, fontsize=9.5)
    panel(d, "D", "Cumulative translation with folding", "Change from intact (%)")
    for arm, dec, name, col, ls in [
        ("disable_catalysis", "sensitive", "Disable catalysis", ORANGE, "-"),
        ("stop_loading", "sensitive", "Stop loading", BLUE, "-"),
        ("disable_catalysis", "neutral", "Disable with neutral decoding", INK, "--"),
    ]:
        baseline = data["fold", dec, "intact"]["formed_residues"][1:]
        change = 100 * (data["fold", dec, arm]["formed_residues"][1:] / baseline - 1)
        d.plot(t[1:], change, color=col, ls=ls, label=name)
        if arm == "disable_catalysis" and dec == "sensitive":
            d.text(
                15.9, change[-1] - 0.06, f"{change[-1]:.3f}%", ha="right", color=ORANGE, fontsize=10
            )
    d.set_ylim(-0.82, 0.06)
    d.legend(loc="lower left", borderaxespad=0.2)
    finish(
        f,
        out / "pulse.png",
        "A   Zhang et al. (2020), Fig. S2D. The measured starting fraction initializes both models. The simulated curves nearly coincide.",
        "B–D   Simulations. Both interventions target QTRT1 and QTRT2. Translation is relative to the matching intact decoding rule. 1 U = 0.94 amol per cell.",
    )


def recovery(out):
    fields = [
        "dose_h",
        "tgt_u",
        "QTRT1_chains_h",
        "QTRT1_ready_u_h",
        "QTRT2_ready_u_h",
        "QTRT1_mrna_synthesis_h",
        "QTRT2_mrna_synthesis_h",
    ]
    data = groups(out, "restart.csv.gz", ["variant", "gate", "gene", "arm"], fields)
    rec = {(r["variant"], r["gate"], r["gene"]): r for r in table(out, "recovery.csv")}

    def line(v, gate, gene, key):
        held, resumed = (data[v, gate, gene, a] for a in ("hold", "resume"))
        sham = data[v, "none", "both", "sham"]
        return resumed["dose_h"], 100 * (resumed[key] - held[key]) / (sham[key] - held[key])

    def marker(ax, x, color):
        ax.scatter(x, 50, s=46, edgecolor=PAPER, c=color, zorder=5)

    f, (a, b, c, d) = frame(
        "Folding delays delivery by minutes. Enzyme recovery takes hours.",
        "Block one gene for 20 hours, then add 10 nM queuine. The restored and still-blocked arms start from the same living cells.",
        "02     SIMULATED RECOVERY",
    )
    for x in (a, c, d):
        x.axhline(50, color=MUTED, lw=1.0, ls=":")
        percent(x)
    panel(a, "A", "Resume QTRT1 ribosome loading", "Response")
    a.set_xlim(0, 40)
    a.set_xlabel("Minutes after restoration")
    for v, name, col, ls in [("direct", "Direct", INK, "--"), ("fold", "Folding", TEAL, "-")]:
        t, y = line(v, "loading", "QTRT1", "QTRT1_ready_u_h")
        t50 = float(rec[v, "loading", "QTRT1"]["delivery50_min"])
        a.plot(t * 60, y, color=col, ls=ls, label=f"{name}   {t50:.2f} min")
        marker(a, t50, col)
    a.legend(loc="lower right", title="Delivery half-response", title_fontsize=10)
    panel(b, "B", "Assembled TGT after the QTRT1 block", "Active complex (U per cell)")
    b.set_xlim(-20, 48)
    b.set_xticks([-20, -10, 0, 12, 24, 36, 48])
    b.set_ylim(0, 0.122)
    b.set_yticks([0, 0.025, 0.05, 0.075, 0.1])
    b.set_xlabel("Hours relative to restoration")
    b.axvspan(-20, 0, color="#eef2f4")
    b.axvline(0, color=MUTED, lw=1, ls=":")
    for arm, gate, gene, col, ls in [
        ("sham", "none", "both", MUTED, ":"),
        ("resume", "loading", "QTRT1", TEAL, "-"),
        ("hold", "loading", "QTRT1", ORANGE, "--"),
    ]:
        pre = data["fold", gate, gene, "before"]
        post = data["fold", gate, gene, arm]
        b.plot(post["dose_h"], post["tgt_u"], color=col, ls=ls)
        if arm != "hold":
            b.plot(pre["dose_h"], pre["tgt_u"], color=col, ls=ls)
    b.text(-10, 0.013, "Loading\nblocked", ha="center", color=MUTED, fontsize=9)
    b.text(41, 0.112, "Sham", ha="center", color=MUTED, fontsize=9)
    b.text(28, 0.078, "Restored", color=TEAL, fontsize=10)
    b.text(18, 0.016, "Still blocked", color=ORANGE, fontsize=10)
    panel(c, "C", "Resume transcription for one gene", "Usable RNA arrival response")
    c.set_xlim(0, 135)
    c.set_xticks([0, 30, 60, 90, 120])
    c.set_xlabel("Minutes after restoration")
    for gene, col in [("QTRT1", TEAL), ("QTRT2", BLUE)]:
        for v, ls in [("span", "--"), ("rna", "-")]:
            t, y = line(v, "transcription", gene, gene + "_mrna_synthesis_h")
            t50 = float(rec[v, "transcription", gene]["mrna_arrival50_min"])
            name = "span" if v == "span" else "processed"
            c.plot(t * 60, y, color=col, ls=ls, label=f"{gene} {name}    {t50:.1f} min")
            marker(c, t50, col)
    c.legend(loc="lower right", fontsize=8.8, borderaxespad=0.15)
    panel(d, "D", "TGT after transcription resumes", "Assembled TGT response")
    d.set_xlim(0, 48)
    d.set_xticks(np.arange(0, 49, 8))
    d.set_xlabel("Hours after restoration")
    for gene, col in [("QTRT1", TEAL), ("QTRT2", BLUE)]:
        for v, ls in [("direct", "--"), ("both", "-")]:
            t, y = line(v, "transcription", gene, "tgt_u")
            t50 = float(rec[v, "transcription", gene]["tgt50_h"])
            d.plot(t, y, color=col, ls=ls, label=f"{gene} {v}    {t50:.2f} h")
            marker(d, t50, col)
    d.legend(loc="lower right", fontsize=8.6, borderaxespad=0.15)
    finish(
        f,
        out / "recovery.png",
        "A, C, D   Response = (restored − still blocked) / (sham − still blocked). Dots mark the first crossing of 50%. The sham was never blocked.",
        "B   Folding enabled. C   Span uses elongation alone. Processed adds pause, residual processing and export. D   Both delays include folding and RNA transit.",
    )


def observed(out):
    rows = list(table(out, "observations.csv"))
    q = defaultdict(list)
    growth = defaultdict(list)
    for row in rows:
        if row["key"] in ("q_joint4", "q_joint_s3"):
            q[row["variant"], int(row["dose"]), row["species"]].append(row)
        if row["key"] == "singh_fold":
            growth[row["variant"]].append(row)
    f = plt.figure(figsize=(14, 9))
    grid = f.add_gridspec(
        3,
        6,
        left=0.075,
        right=0.97,
        top=0.78,
        bottom=0.147,
        hspace=0.65,
        wspace=0.24,
        height_ratios=(1, 1, 1.22),
    )
    f.text(
        0.04,
        0.952,
        "HELA    /    QTRT1 + QTRT2      •      03     DEVELOPMENT DATA",
        weight="bold",
        color=TEAL,
        fontsize=9,
    )
    f.text(
        0.04,
        0.902,
        "Folding barely changes the error at either queuine dose",
        fontsize=20,
        weight="bold",
    )
    f.text(
        0.04,
        0.862,
        "HeLa tRNA modification at two doses. Direct and folded delivery are nearly indistinguishable at the measured times.",
        fontsize=11,
        color=MUTED,
    )
    items = [
        ("His", "His Q"),
        ("Asn", "Asn Q"),
        ("Asp", "Asp total"),
        ("Tyr", "Tyr total"),
        ("Asp_Q", "Asp Q only"),
        ("Tyr_Q", "Tyr Q only"),
    ]
    impact = []
    for i, dose in enumerate((10, 1000)):
        for j, (species, title) in enumerate(items):
            ax = f.add_subplot(grid[i, j])
            ax.set_axisbelow(True)
            ax.grid(axis="y", color=GRID, lw=0.75)
            aa, bb = (q[v, dose, species] for v in ("direct", "fold"))
            if i == 0:
                ax.set_title(title, color=INK, weight="bold", loc="left", fontsize=11.7, pad=8)
            if j == 0:
                ax.set_ylabel(
                    "10 nM" if i == 0 else "1 µM",
                    color=INK,
                    weight="bold",
                    fontsize=12,
                    labelpad=12,
                )
            values = lambda rr, key: np.array([float(z[key]) for z in rr])
            t = values(aa, "time_h")
            tplot = np.sqrt(t)
            obs = values(aa, "observed")
            direct, fold = (values(data, "predicted") for data in (aa, bb))
            ax.plot(tplot, fold * 100, lw=3.2, color=TEAL, label="Folding")
            ax.plot(tplot, direct * 100, lw=1.4, color=INK, ls=(0, (3, 2)), label="Direct")
            ax.scatter(
                tplot[1:],
                obs[1:] * 100,
                color=ORANGE,
                s=30,
                edgecolor=PAPER,
                lw=0.7,
                zorder=4,
                label="HeLa",
            )
            ax.scatter(
                tplot[:1],
                obs[:1] * 100,
                edgecolor=ORANGE,
                s=25,
                facecolor=PAPER,
                lw=1.2,
                zorder=5,
                label="Start",
            )
            ax.set_xlim(-0.06, 4.08)
            ax.set_xticks(np.sqrt([0, 1, 4, 8, 16]), [0, 1, 4, 8, 16])
            ax.set_ylim(-4, 106)
            ax.set_yticks([0, 50, 100], ["0%", "50%", "100%"] if j == 0 else ["", "", ""])
            if i == j == 0:
                f.legend(
                    *ax.get_legend_handles_labels(),
                    ncol=4,
                    loc="center right",
                    bbox_to_anchor=(0.98, 0.817),
                    fontsize=10,
                )
            impact.append((i, j, 100 * np.mean((np.abs(fold - obs) - np.abs(direct - obs))[1:])))
    f.text(
        0.075,
        0.361,
        "Hours after queuine addition  ·  square-root spacing to show the first hour",
        color=MUTED,
        fontsize=10,
    )
    c = f.add_subplot(grid[2, :3])
    d = f.add_subplot(grid[2, 3:])
    pos = d.get_position()
    d.set_position([pos.x0 + 0.026, pos.y0, pos.width - 0.026, pos.height])
    c.set_title(
        "Change in mean absolute error with folding",
        fontsize=12,
        loc="left",
        weight="bold",
        color=INK,
        pad=12,
    )
    c.set_ylabel("Change (percentage points)")
    c.set_axisbelow(True)
    c.grid(axis="y", color=GRID, lw=0.75)
    for i, name, col in [(0, "10 nM", TEAL), (1, "1 µM", BLUE)]:
        y = [v for k, _, v in impact if k == i]
        c.bar(np.arange(6) + 0.17 * (2 * i - 1), y, width=0.31, color=col, label=name)
    c.axhline(0, color=INK, lw=0.7)
    c.set_xticks(np.arange(6), [name.replace(" ", "\n", 1) for _, name in items], fontsize=9)
    c.legend(loc="upper right")
    d.set_title(
        "Viable cell count at 72 hours", fontsize=12, loc="left", weight="bold", color=INK, pad=12
    )
    d.set_axisbelow(True)
    d.grid(axis="y", color=GRID, lw=0.75)
    d.set_ylabel("Fold over inoculum")
    d.set_xlabel("Glucose in renewed medium (mM)")
    rr = growth["direct"]
    v = np.arange(len(rr))
    for data, color, offset, marker, label in [
        (rr, INK, -0.1, "s", "Direct"),
        (growth["fold"], TEAL, 0, "o", "Folding"),
    ]:
        d.scatter(
            v + offset, values(data, "predicted"), color=color, s=40, marker=marker, label=label
        )
    d.errorbar(
        v + 0.1,
        values(rr, "observed"),
        yerr=values(rr, "halfwidth"),
        color=ORANGE,
        lw=1.25,
        capsize=3,
        fmt="o",
        ms=5,
        label="HeLa",
    )
    d.set_xlim(-0.35, len(v) - 0.62)
    d.set_ylim(0, 7.2)
    d.set_xticks(v, [r["glucose_mM"] for r in rr])
    d.legend(ncol=3, loc="upper left")
    finish(
        f,
        out / "observed.png",
        "Zhang et al. (2020), Figs. S2 and S3. Filled points are 108 observations. Asp and Tyr totals include their respective sugar derivatives. Starts are unscored.",
        "Singh et al. (2020), Fig. 4A, vehicle. Bars show an assumed figure-reading allowance. Medium renewal every 16 h is a model assumption. Both studies informed development.",
    )


def lag(out):
    cols = [
        "delay_to_dose_h",
        "resume_tgt_u",
        "hold_tgt_u",
        "resume_vs_direct_4h",
        "resume_Asn4",
        "hold_Asn4",
        "interaction_peak",
        "interaction_peak_h",
        "interaction_4h",
    ]
    data = groups(out, "dose_lags.csv", ["variant", "gate", "gene"], cols)
    direct, rna = (data[v, "transcription", "QTRT2"] for v in ("direct", "rna"))
    delays = direct["delay_to_dose_h"]
    f, (a, b, c, d) = frame(
        "When the dose arrives changes what the Asn signal means",
        "Simulated 20 h interruption, followed by restoration or continued block. The 10 nM dose is added 0–36 h after the split.",
        "04     TIMING",
    )
    for ax in (a, b, c, d):
        ax.set_xlim(-1, 37)
        ax.set_xlabel("Hours from split to dose")
        ax.set_xticks(delays, [str(int(h)) for h in delays])
    for ax in (b, c, d):
        ax.axhline(0, c=MUTED, lw=0.9)
    panel(a, "A", "TGT after QTRT2 transcription block", "Complex at dose (U per cell)")
    for data_set, color, name in [(direct, INK, "Direct"), (rna, TEAL, "RNA transit")]:
        for arm, marker, style, label in [
            ("resume", "o", "-", "restored"),
            ("hold", "s", "--", "held"),
        ]:
            a.plot(
                delays,
                data_set[arm + "_tgt_u"],
                color=color,
                marker=marker,
                ls=style,
                ms=6,
                mec=PAPER,
                label=f"{name}, {label}",
            )
    a.set_ylim(0.012, 0.105)
    a.set_yticks([0.02, 0.04, 0.06, 0.08, 0.10])
    a.legend(loc="lower left", fontsize=8.8)
    panel(b, "B", "Effect of RNA transit on QTRT2 arms", "Asn change at 4 h (points)")
    for values, name, col, marker, ls in [
        (rna["resume_vs_direct_4h"], "Restored", TEAL, "o", "-"),
        (rna["hold_Asn4"] - direct["hold_Asn4"], "Held", BLUE, "s", "--"),
        (rna["interaction_4h"], "Restored minus held", ORANGE, "o", "-"),
    ]:
        b.plot(delays, 100 * values, color=col, ls=ls, marker=marker, ms=6, mec=PAPER, label=name)
    b.set_ylim(-0.88, 1.0)
    b.legend(loc="upper right", fontsize=8.8)
    panel(c, "C", "RNA transit after a transcription block", "Peak Asn contrast (points)")
    panel(d, "D", "Folding after a ribosome loading block", "Peak Asn contrast (points)")
    for axis, variant, gate, floor, top in [
        (c, "rna", "transcription", -4.26, 0.55),
        (d, "fold", "loading", -0.27, 0.034),
    ]:
        for gene, col, marker in [("QTRT1", TEAL, "o"), ("QTRT2", BLUE, "s")]:
            z = data[variant, gate, gene]
            y = 100 * z["interaction_peak"]
            axis.plot(
                delays,
                y,
                c=col,
                ls="-" if gene == "QTRT1" else "--",
                marker=marker,
                ms=6,
                mec=PAPER,
                label=gene,
            )
            i = np.argmax(abs(y))
            if (axis == c and gene == "QTRT2") or (axis == d and gene == "QTRT1"):
                axis.text(
                    delays[i],
                    y[i] - 0.085 * (top - floor),
                    f"{y[i]:.3f}",
                    color=col,
                    ha="center",
                    weight="bold",
                    fontsize=9.8,
                )
        axis.set_ylim(floor, top)
        axis.legend(ncol=2, loc="upper right", fontsize=9, borderaxespad=0.02)
    finish(
        f,
        out / "timing.png",
        "B   Percentage point change from direct delivery in each arm, four hours after the dose. RNA transit preserves in-flight messages when new entry stops.",
        "C–D   Change from direct in the restored-minus-held effect. Each point is the largest absolute difference in 16 h with its sign retained. Scales differ.",
    )


def ages(out):
    tags = groups(
        out,
        "tagged_exchange.csv",
        ["variant", "gate", "gene", "arm"],
        [
            "dose_h",
            "original_complex_u",
            "older_chain_paired_since_split_u",
            "post_completion_paired_u",
            "post_completion_share",
            "Asn_retained",
            "Asn_from_original",
            "Asn_from_older_chain_paired_since_split",
            "Asn_from_post_completion",
            "Asn_post_completion_share",
        ],
    )
    half = {
        (r["variant"], r["gate"], r["gene"]): r
        for r in table(out, "chain_ages.csv")
        if r["arm"] == "resume"
    }
    rec = {(r["variant"], r["gate"], r["gene"]): r for r in table(out, "recovery.csv")}
    key = ("fold", "loading", "QTRT1")
    profile = tags[(*key, "resume")]
    t = profile["dose_h"]
    f, (a, b, c, d) = frame(
        "Older QTRT1 chains still account for most Asn marks at 24 hours",
        "QTRT1 loading resumes with folding enabled after a 20 h block. A virtual label follows chains completed after restoration.",
        "05     SUBUNIT AGE",
    )
    for ax in (a, b, c):
        ax.set_xlim(0, 72)
        ax.set_xticks(range(0, 73, 12))
        ax.set_xlabel("Hours since restoration")
    colors = [INK, "#94afc6", TEAL]
    panel(a, "A", "TGT by the age of its QTRT1 chain", "Assembled complex (U per cell)")
    a.stackplot(
        t,
        *(
            profile[k]
            for k in (
                "original_complex_u",
                "older_chain_paired_since_split_u",
                "post_completion_paired_u",
            )
        ),
        colors=colors,
        linewidth=0,
    )
    a.set_ylim(0, 0.135)
    a.set_yticks([0, 0.025, 0.05, 0.075, 0.1, 0.125])
    a.text(4, 0.016, "Original pair", color=PAPER, fontsize=10, weight="bold")
    a.annotate(
        "Older chain in a new pair",
        xy=(22, 0.041),
        xytext=(24, 0.115),
        arrowprops={"arrowstyle": "-", "color": INK, "lw": 1},
        color=INK,
        fontsize=9.5,
    )
    a.text(50, 0.057, "New QTRT1", color=PAPER, weight="bold", fontsize=10)
    panel(b, "B", "Source of current Asn marks", "Fraction of all Asn tRNA")
    percent(b)
    b.stackplot(
        t,
        *(
            100 * profile[k]
            for k in (
                "Asn_from_original",
                "Asn_from_older_chain_paired_since_split",
                "Asn_from_post_completion",
                "Asn_retained",
            )
        ),
        colors=colors + ["#ebad72"],
        linewidth=0,
    )
    b.text(11, 33, "Original pair", color=PAPER, weight="bold", fontsize=10)
    b.text(46, 74, "New QTRT1", color=PAPER, weight="bold", fontsize=10)
    b.text(38, 12, "Same colors as A", color=PAPER, fontsize=9)
    panel(c, "C", "Share attributable to new QTRT1", "Share within each group")
    percent(c)
    c.axhline(50, color=MUTED, lw=1, ls=":")
    for name, field, key2, col, style in [
        ("Assembled TGT", "post_completion_share", "new_target_in_complex_half_h", TEAL, "-"),
        ("Asn marks", "Asn_post_completion_share", "new_target_in_Asn_half_h", ORANGE, "--"),
    ]:
        c.plot(t, 100 * profile[field], c=col, ls=style, label=name)
        x = float(half[key][key2])
        c.scatter(x, 50, s=47, edgecolor=PAPER, c=col, zorder=5)
        c.text(
            x - 1 if col == TEAL else x + 1,
            57 if col == TEAL else 40,
            f"{x:.1f} h",
            color=col,
            weight="bold",
            ha="left" if col == ORANGE else "right",
            fontsize=10,
        )
    c.legend(loc="upper left")
    panel(d, "D", "Three times that answer different questions", "Blocked gene")
    d.set_xlabel("Hours since restoration")
    d.set_xlim(0, 60)
    d.set_xticks(range(0, 61, 10))
    labels = []
    for i, (gene, gate, v) in enumerate(
        [
            ("QTRT1", "loading", "fold"),
            ("QTRT2", "loading", "fold"),
            ("QTRT1", "transcription", "both"),
            ("QTRT2", "transcription", "both"),
        ]
    ):
        labels.append(gene + "    " + ("Load" if gate == "loading" else "RNA"))
        k = v, gate, gene
        m = half[k]
        values = [
            float(rec[k]["tgt50_h"]),
            float(m["new_target_in_complex_half_h"]),
            float(m["new_target_in_Asn_half_h"]),
        ]
        d.plot([values[0], values[-1]], [i, i], c=GRID, lw=3)
        for val, col, mark, label in zip(
            values, [INK, TEAL, ORANGE], ["s", "o", "D"], ["Response", "TGT", "Asn marks"]
        ):
            d.scatter(
                val,
                i + {"s": -0.055, "o": 0.055, "D": 0}[mark],
                color=col,
                marker=mark,
                s=56,
                edgecolor=PAPER,
                zorder=4,
                label=label if i == 0 else None,
            )
    d.set_ylim(3.5, -1.15)
    d.set_yticks(range(4), labels, fontsize=9)
    d.set_ylabel("")
    d.legend(loc="upper left", ncol=3, borderaxespad=0.1, handlelength=1.0)
    finish(
        f,
        out / "ages.png",
        "A–C    The label follows completed chains on old or new messages. Orange in B marks the small tRNA fraction already modified at the split.",
        "D    TGT half-response, 50% of TGT carrying a new chain, and 50% of Asn marks made by that population. RNA rows include transcript transit and folding.",
    )


def requirements(out):
    f, (a, b, c, d) = frame(
        "Three intervals exceed the capacity of the modeled enzyme",
        "Minimum catalytic capacity for the four measured tRNA changes together. Each bar is divided by its own interval length.",
        "06     SHARED TGT",
    )
    data = [r for r in table(out, "joint_capacity.csv") if r["variant"] == "direct"]
    pools = list(table(out, "pool_sensitivity.csv"))
    for axis, dose, letter, name in [(a, 10, "A", "10 nM queuine"), (b, 1000, "B", "1 µM queuine")]:
        rows = [r for r in data if float(r["dose_nM"]) == dose]

        def field(k):
            return np.array([float(row[k]) for row in rows])

        start, end = field("start_h"), field("end_h")
        dt = end - start
        idx = np.arange(len(start))
        panel(axis, letter, name, "Capacity (U per hour)")
        base = field("exchange_floor_u") / dt
        extra = field("shared_term_u") / dt
        axis.bar(idx, base, color=TEAL, width=0.64, label="Net exchanges")
        axis.bar(idx, extra, bottom=base, color="#9cb9ce", width=0.64, label="Shared binding term")
        axis.plot(
            idx, field("active_capacity_u") / dt, color=INK, ls="--", lw=1.8, label="Direct TGT"
        )
        axis.plot(
            idx,
            field("all_eligible_capacity_u") / dt,
            color=ORANGE,
            lw=1.8,
            label="All eligible pairs",
        )
        axis.scatter(
            idx,
            field("modeled_capacity_with_free_q_u") / dt,
            s=34,
            marker="D",
            color=PURPLE,
            edgecolor=PAPER,
            zorder=4,
            label="With modeled free base",
        )
        axis.set_xticks(
            idx, [f"{i:g}–{j:g}" for i, j in zip(start, end)], rotation=26, fontsize=8.5
        )
        axis.set_xlabel("Measured interval (h)")
        axis.set_xlim(-0.7, len(start) - 0.3)
        axis.set_ylim(0, 5.5)
        axis.set_yticks([0, 1, 2, 3, 4])
        if axis == a:
            handles, legend = axis.get_legend_handles_labels()
            axis.legend(handles[:2], legend[:2], loc="upper left", ncol=2, fontsize=9)
        else:
            handles, legend = axis.get_legend_handles_labels()
            axis.legend(
                handles[2:], legend[2:], loc="upper left", ncol=3, fontsize=8.5, columnspacing=0.9
            )
    for axis, dose, t0, letter, title in [
        (c, 10, 3, "C", "10 nM, 3–4 h"),
        (d, 1000, 1.5, "D", "1 µM, 1.5–2 h"),
    ]:
        rows = [r for r in pools if float(r["dose_nM"]) == dose and float(r["start_h"]) == t0]
        panel(axis, letter, title + " across tRNA pool estimates", "Required / available")

        def ratio(k):
            return [float(r["favorable_u"]) / float(r[k]) for r in rows]

        idx = np.arange(len(rows))
        axis.axhline(1, color=MUTED, lw=1.1, ls=":")
        active, limit = ratio("active_capacity_u"), ratio("all_eligible_capacity_u")
        axis.vlines(idx, limit, active, color="#b6c8d2", lw=2, zorder=1)
        axis.scatter(idx, active, c=INK, marker="s", label="Direct TGT", s=42, zorder=4)
        axis.scatter(idx, limit, c=ORANGE, marker="o", label="All eligible pairs", s=44, zorder=4)
        axis.set_xticks(
            idx,
            ["Shared", "Equal", "Array", "RNA-seq", "Array\nratios", "RNA-seq\nratios"],
            fontsize=9,
        )
        axis.set_xlim(-0.5, len(idx) - 0.5)
        axis.set_ylim(0.78, 2.45)
        axis.set_yticks([1, 1.4, 1.8, 2.2])
        axis.legend(
            loc="upper right", ncol=1, fontsize=9, frameon=True, framealpha=1, edgecolor="none"
        )
    finish(
        f,
        out / "capacity.png",
        "A–B   Zhang et al. (2020), Fig. S2. The bound ignores tRNA retirement. The direct and all-paired ceilings assume saturating free queuine.",
        "C–D   Ratios above one imply a shortfall even with favorable figure readings. Only the arithmetic uses alternate pools. The cell parameters stay fixed.",
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    pulse(root)
    recovery(root)
    observed(root)
    ages(root)
    if (root / "joint_capacity.csv").is_file():
        requirements(root)
    if (root / "dose_lags.csv").is_file():
        lag(root)
