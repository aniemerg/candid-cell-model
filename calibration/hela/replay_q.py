"""Physical-dose replay, S3 culture history and downstream oxygen demand."""

from dataclasses import replace

from runs.hela.cell import Cell, CellConfig, s
from runs.hela.profile import load_profile
from .ledger import one, subset
from .replay import point


def pulse(run, tag):
    from .qdata import DOSES, LABELS, TIMES, assays
    from .measures import first_cross

    obs = assays()
    run.source("data/zhang/measurements", "integrated/pulse")
    archive = {
        (float(r["dose_nM"]), r["form"], float(r["time_h"]), r["scenario"]): float(r["predicted"])
        for r in subset("integrated/pulse")
    }
    curves = {}
    crossings = []
    for i, d in enumerate(DOSES):
        p = load_profile()
        cfg = CellConfig(well=s.Exposure(base_nm=d), start_fractions=tuple(p.starts[d]))
        if tag == "shared":
            from runs.hela.shared import configure

            cfg = configure(cfg)
        elif tag == "finite":
            cfg = replace(cfg, kinetics=s.Salvage(trna_loss_h=0.0))
        elif tag == "renewal":
            cfg = replace(cfg, kinetics=s.Salvage())
        rows = Cell(cfg).integrate(TIMES, rtol=run.rtol).rows()
        run.balance(f"{d} nM", rows)
        for j, g in enumerate(LABELS):
            y = obs.measured[i, j]
            pred = [r["fraction_" + g] for r in rows]
            label = f"{g.replace('_Q', ' (Q)')} · {d} nM"
            curves[d, g] = [
                point(
                    label,
                    t,
                    f"{t:g} h",
                    y[k],
                    pred[k],
                    archive[d, g, t, "quasi_buffered"],
                    use=t > 0,
                    width=0.0005,
                )
                for k, t in enumerate(TIMES)
            ]
            if j < 4:
                a, b = [first_cross(TIMES, v)["crossing_h"] for v in (y, pred)]
                crossings.append(
                    dict(
                        label=label,
                        observed_h=a,
                        predicted_h=b,
                        error_h=b - a if a is not None and b is not None else None,
                    )
                )
    for key, gs in (("q_joint", LABELS[:2]), ("q_joint4", LABELS[:4]), ("q_joint_s3", LABELS[4:])):
        zz = [v for d in (10, 1000) for g in gs for v in curves[d, g]]
        run.measure(
            key,
            zz,
            plot="line",
            axis="Time after addition (h)",
            uncertainty="Reading range",
            caption="The zero-hour measurement initializes each curve and carries no score. Lines join the sampling times.",
        )
        if key == "q_joint4":
            run.scores[key]["crossings"] = crossings
    z = [replace(v, reference=archive[10, "Asn", v.x, "finite_export"]) for v in curves[10, "Asn"]]
    run.measure(
        "asn_low",
        z,
        plot="line",
        axis="Time after addition (h)",
        uncertainty="Reading range",
        caption="This was the first pilot’s challenge. The connected model has since used it in development.",
    )


def s3(run, tag):
    from .langgut_conditions import prepare, dose
    from .langgut_release import observed

    run.source("data/langgut/fig1_digitized", "langgut/clock_points")
    for o in (21, 7):
        start = prepare(tag, o, run.rtol)
        pred = {}
        for arm in ("a", "b"):
            z = dose(start[arm], arm, tag, o, rtol=run.rtol)
            run.balance(f"{o}% O₂ · {arm}", z)
            for v in z:
                pred[arm, v["time_h"]] = v
        for k, analyte, endpoint in (("base", "A", "q_whole_nM"), ("bound", "B", "Q_fraction")):
            pts = []
            for r in observed():
                if r["oxygen"] != o or r["panel"] != analyte:
                    continue
                a, t = r["arm"], r["time_h"]
                old = one(
                    "langgut/clock_points",
                    scenario="reference",
                    endpoint=endpoint,
                    oxygen=o,
                    arm=a,
                    time_h=int(t),
                )
                series = "Fresh medium" if a == "a" else "Two-day medium"
                pts.append(
                    point(
                        series,
                        t,
                        f"{int(t)} h",
                        r["observed"],
                        pred[a, t][endpoint],
                        old["predicted"],
                        width=r["read"],
                    )
                )
            run.measure(
                f"s3_clock_{k}_{o}",
                pts,
                plot="line",
                axis="Hours since q addition",
                uncertainty="Reading range",
                caption="Both cultures received fresh medium on day 2. One received q immediately, the other on day 4. Only the latter’s 24 h endpoint was available.",
            )


def restoration(run, tag):
    from .q_rescue import hypothesis
    from .q_rescue_release import observed
    from .langgut_conditions import prepare, dose

    run.source("data/langgut/fig2_digitized", "q_activity/parameters", "q_rescue/points")
    condition = hypothesis()[tag]
    control = prepare("late", 7, run.rtol)["b"]
    z = {}
    for a in sorted(set(condition.values())):
        trace = dose(control, "b", tag, 7, samples=(0.0, 8.0), tgt=a, q_nM=150.0, rtol=run.rtol)
        run.balance(f"8 h · activity {a:.5g}", trace)
        z[a] = trace[-1]["Q_fraction"]
    obs = observed()
    for endpoint, key in (
        ("occupancy", "s3_occupancy"),
        ("delta", "s3_stimuli"),
        ("TPA", "s3_tpa"),
    ):
        pts = []
        for i, (g, v) in enumerate(condition.items()):
            if (endpoint == "delta" and g == "q") or (endpoint == "TPA" and g != "TPA"):
                continue
            baseline = one(
                "q_rescue/points",
                protocol="caption",
                condition=g,
                model="unchanged",
                endpoint=endpoint,
            )
            diff = endpoint != "occupancy"
            p = z[v] - (z[condition["q"]] if diff else 0.0)
            y = obs[g][0] - (obs["q"][0] if diff else 0.0)
            label = {"q": "q only", "both": "EGF + PDGF"}.get(g, g)
            pts.append(
                point(
                    "8 h", i, label, y, p, baseline["predicted"], width=None if diff else obs[g][1]
                )
            )
        run.measure(
            key,
            pts,
            uncertainty="SEM" if endpoint == "occupancy" else "",
            caption="Figure-specific timing, 8 h after 150 nM q. Changes use the common q-only arm as denominator-free subtraction.",
        )


def respiration(run, tag):
    from . import q_respiration, q_coupling

    run.source(
        "data/q_respiration/fig3_cde",
        "data/q_respiration/fig3_klm",
        "frozen/q_coupling/ratios",
        "q_coupling/contrasts",
    )
    pairs = {
        d: q_respiration.run(tag, d, *q_coupling.candidate(tag, d), rtol=run.rtol)
        for d in (0, 1000)
    }
    run.balance("q depletion versus addition", list(pairs.values()))
    for k, panel, field in (
        ("q_basal", "C", "basal_pmol_s_million"),
        ("q_leak", "D", "leak_pmol_s_million"),
        ("q_efficiency", "K", "substrate_ATP_per_O"),
        ("q_atp", "M", "ATP_well_pmol"),
    ):
        src = "data/q_respiration/fig3_" + ("cde" if panel in "CD" else "klm")
        a, b = [
            float(one(src, panel=panel, condition=name)["mean"]) for name in ("q_minus", "q_plus")
        ]
        old = (
            one("frozen/q_coupling/ratios", scenario="reference", panel=panel)
            if panel in "CD"
            else one("q_coupling/contrasts", scenario="reference", panel=panel, primary=1)
        )
        run.measure(
            k,
            [
                point(
                    "48 h",
                    0,
                    "q− / q+",
                    a / b,
                    pairs[0][field] / pairs[1000][field],
                    old["predicted"],
                )
            ],
            caption="Deficient over supplemented. A ratio of one means no change between conditions.",
        )


def salvage(run, tag):
    from . import q_salvage as q

    run.source("data/hung/lcms", "hung/other_bars", "q_salvage/metrics")
    by, records = q.trial(tag, rtol=run.rtol)
    for g, z in by.items():
        run.balance(g, z)
    for endpoint in q.ENDPOINTS:
        pts = []
        for i, r in enumerate(q.group(records, endpoint)):
            group = "WT" if r["genotype"] == "WT" else "QNG1 knockout"
            molecule = "Q-5′MP" if r["analyte"] == "Q5MP" else r["analyte"]
            compartment = "Cell" if r["compartment"] == "cytosol" else "Medium"
            pts.append(
                point(
                    group,
                    i,
                    f"{compartment} {molecule}",
                    r["observed"],
                    r["predicted"],
                    r["reference"],
                    width=r["width"],
                )
            )
        run.measure(
            "salvage_" + endpoint,
            pts,
            uncertainty="Reading range",
            caption="250 nM queuosine for 24 h. Amounts per 2 mL well. The reading range covers two pixels. Q is the nucleoside and q the base.",
        )
