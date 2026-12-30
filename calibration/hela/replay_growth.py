"""Live population and membrane-integrity assays. Match the denominator of each study."""

from statistics import mean, stdev

from runs.hela.cell import Cell
from runs.hela.survival import calibrated
from .ledger import one, subset
from .replay import point


def density(run, tag):
    from .density_transfer import options, TIMES, assay

    run.source("data/density/hela_wt.csv.gz", "density/wt_points", "density/development")
    case = "unrestricted" if tag == "shared" else tag
    cfg, u = next((a, b) for name, a, b in options() if name == case)
    if tag == "shared":
        from runs.hela.shared import configure

        cfg = configure(cfg)
    rows = Cell(cfg).integrate(TIMES, u, rtol=run.rtol).rows()
    run.balance("WT", rows)
    obs = list(assay("hela_wt").values())
    z = []
    for i, r in enumerate(rows):
        t = r["time_h"]
        x = [a[i] for a in obs]
        ref = one("density/wt_points", scenario="unrestricted", hours=int(t))
        z.append(
            point(
                "WT",
                t,
                f"{t:g} h",
                mean(x),
                r["cells"] / cfg.well.initial_cells,
                ref["predicted"],
                use=t > 0,
                width=stdev(x),
            )
        )
    run.measure(
        "density_wt",
        z,
        mode="log2",
        plot="line",
        axis="Hours",
        unit="fold over start",
        uncertainty="SD across columns",
        caption="Object counts normalized to each source column at zero. Only later times are scored.",
    )


def count_assay(run, tag, viability):
    from . import viable_counts, glucose_counts as gc, glucose_counts_release as release

    start, truth = gc.anchors(), release.released()
    key = "viable_counts" if viability else "counts"
    folder = "viable_counts" if viability else "glucose_counts"
    baseline = "adaptive_arrest" if viability else "unrestricted"
    run.source(
        "data/glucose_adaptation/" + gc.BAR,
        "data/glucose_adaptation/sci_2025_remaining",
        folder + "/points",
        "density/development",
    )
    data = []
    for m, (n, w) in start.items():
        rows = (
            viable_counts.simulate(m, "adaptive", tag, rtol=run.rtol)
            if viability
            else gc.project(tag, m, n, w, rtol=run.rtol)
        )
        run.balance(m, rows)
        data.extend(rows)
    pts, contrasts, _ = release.compare(data, start, truth)
    points = []
    for m, (n, w) in start.items():
        series = {"M2": "5.55 mM", "MC": "25 mM"}[m]
        points.append(point(series, 24, "24 h", n, n, n, use=False, width=w))
        for z in pts:
            if z["medium"] != m:
                continue
            t = z["time_h"]
            ref = one(folder + "/points", scenario=baseline, medium=m, time_h=t)
            points.append(
                point(
                    series,
                    t,
                    f"{t:g} h",
                    z["observed"],
                    z["predicted"],
                    ref["predicted"],
                    width=z["halfwidth"],
                )
            )
    run.measure(
        key,
        points,
        mode="log2",
        plot="line",
        axis="Hours since plating",
        unit="cells/mL",
        uncertainty="Reading range",
        caption="The 24 h count starts each arm. No observations after that time initialize the trajectories.",
    )
    if not viability:
        run.source("glucose_counts/contrasts")
        pairs = []
        for z in contrasts:
            t = z["time_h"]
            ref = one("glucose_counts/contrasts", scenario=baseline, time_h=t)
            pairs.append(
                point("MC / M2", t, f"{t} h", z["observed"], z["predicted"], ref["predicted"])
            )
        run.measure(
            "counts_ratio",
            pairs,
            plot="line",
            axis="Hours since plating",
            unit="log₂ ratio",
            caption="Log₂ of the ratio of expansions since 24 h. A value of zero means equal expansion.",
        )


def counts(run, tag):
    count_assay(run, tag, False)


def viable(run, tag):
    count_assay(run, tag, True)


def stain(run, tag):
    from . import survival, survival_revision as rev

    path = "data/survival/levy_2024_fig1b"
    run.source(
        path,
        "data/survival/ramirez_peinado_2013_fig1ab",
        "frozen/survival_revision/points",
        "survival/points",
    )
    for study in ("ramirez", "levy"):
        pts = []
        for i, arm in enumerate(("fed", "limited")):
            rows = survival.simulate(
                study, arm, tag, calibrated("stain" if tag == "shared" else tag), rtol=run.rtol
            )
            run.balance(f"{study} {arm}", rows)
            if study == "levy":
                armkey = ("complete_vehicle", "starved_vehicle")[i]
                y = [float(r["pi_positive_fraction"]) for r in subset(path, condition=armkey)]
                prev = one("survival/points", scenario="late_loss", time_h=48, arm=arm)
                pts.append(
                    point(
                        "48 h",
                        i,
                        ("Fed", "1 mM")[i],
                        mean(y),
                        rows[-1]["PI_fraction"],
                        prev["predicted"],
                        width=stdev(y),
                    )
                )
            else:
                for t in (16, 24):
                    y = rev.ramirez()[arm, t]
                    z = next(r for r in rows if r["time_h"] == t)
                    prev = one(
                        "frozen/survival_revision/points", scenario="late_loss", time_h=t, arm=arm
                    )
                    pts.append(
                        point(
                            ("25 mM", "0 mM")[i],
                            t,
                            f"{t} h",
                            y,
                            z["PI_fraction"],
                            prev["predicted"],
                        )
                    )
        if study == "levy":
            run.measure(
                "pi_transfer",
                pts,
                uncertainty="SD across three source values",
                caption="Propidium iodide positive events among recovered cells. This fraction is distinct from loss of living cells.",
            )
            a, b = pts
            run.measure(
                "pi_difference",
                [
                    point(
                        "48 h",
                        0,
                        "1 mM − fed",
                        b.observed - a.observed,
                        b.predicted - a.predicted,
                        b.reference - a.reference,
                    )
                ],
            )
        else:
            run.measure(
                "pi_fit",
                pts,
                plot="line",
                axis="Hours",
                caption="These four points informed the two fitted loss rates.",
            )


def feeding(run, tag):
    from . import singh, singh_release

    run.source(singh_release.PATH, "singh/points", "density/development")
    obs = singh_release.observed()
    levels = {}
    for g in singh.LEVELS:
        rows = singh.simulate(tag, g, rtol=run.rtol)
        run.balance(f"{g} mM", rows)
        levels[g] = rows[-1]["count_fold"]
    for endpoint, key in (("fold", "singh_fold"), ("ratio", "singh_ratio")):
        ratio = endpoint == "ratio"
        pts = []
        for g in singh.LEVELS:
            if ratio and g == 25:
                continue
            old = one("singh/points", scenario="constant", endpoint=endpoint, glucose_mM=g)
            p = levels[g] / (levels[25] if ratio else 1.0)
            y = obs[g][0] / (obs[25][0] if ratio else 1.0)
            pts.append(
                point(
                    "72 h", g, f"{g} mM", y, p, old["predicted"], width=None if ratio else obs[g][1]
                )
            )
        run.measure(
            key,
            pts,
            mode="log2",
            unit="ratio to 25 mM" if ratio else "fold",
            uncertainty="" if ratio else "Reading range",
            caption="Medium replaced every 16 h. The relative endpoint cancels a common starting-count denominator.",
        )
