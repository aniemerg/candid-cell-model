"""Run held parameter combinations without fitting any marker during the replay."""

from .replay import point
from .ledger import one
from .panel_history import HISTORY


def fresh(run, tag):
    from . import q_transient as q

    run.source("q_transient/parameters", "q_transient/points", "data/langgut/fig1_digitized")
    for o in (21, 7):
        before = q.prepare("late", o, run.rtol)["a"]
        z = q.profile(before, o, tag, q.parameters(tag), run.rtol)
        run.balance(f"{o}% O₂", z)
        by = q.points(z)
        for short, key in (("base", "q_whole_nM"), ("bound", "Q_fraction")):
            pts = []
            for v in by:
                if v["endpoint"] != key:
                    continue
                t = int(v["time_h"])
                old = one(
                    "q_transient/points", scenario="constant", oxygen=o, time_h=t, endpoint=key
                )
                pts.append(
                    point(
                        f"{o}% O₂",
                        t,
                        f"{t} h",
                        v["observed"],
                        v["predicted"],
                        old["predicted"],
                        use=not (o == 21 and t == 24 and short == "bound"),
                        width=v["read"],
                    )
                )
            run.measure(
                f"fresh_{short}_{o}",
                pts,
                plot="line",
                axis="Hours since q addition",
                uncertainty="Reading range",
                caption="The nominal 300 nM q dose and medium renewal coincide. A hollow point is a fitted occupancy. Lines join sampled times.",
            )


def conditioning(run, tag):
    from . import conditioning as protocol, conditioning_release as measurement

    run.source(
        "frozen/conditioning/density",
        "data/fuel/conditioning",
        "data/fuel/glycogen_histories",
        "conditioning/points",
    )
    density = float(one("frozen/conditioning/density", scenario=tag)["conditioning_cells_mL"])
    data = []
    for g in protocol.HISTORIES:
        p, z = protocol.assay(tag, g, density, rtol=run.rtol)
        run.balance(f"{g:g} mM", z)
        data += p
    points, _ = measurement.evaluate(data)
    for k, (_, _, note) in HISTORY.items():
        pts = []
        for v in points:
            if v["measure"] != k:
                continue
            g = v["initial_mM"]
            old = one("conditioning/points", scenario="utilization", measure=k, initial_mM=f"{g:g}")
            label = f"{g:g} mM" if k != "memory" else "2.5 / 25 mM"
            pts.append(
                point(
                    "Prior medium",
                    g,
                    label,
                    v["observed"],
                    v["predicted"],
                    old["predicted"],
                    use=not v["anchor"],
                    width=v["sd"],
                )
            )
        run.measure(
            "history_" + k,
            pts,
            uncertainty="Source spread" if k == "medium" else "Source SD",
            caption="The 25 mM value fixes the effective cell density."
            if k == "medium"
            else "Labels give the glucose concentration at the start of conditioning.",
        )


def limitation(run, tag):
    from . import glucose_entry as trial

    run.source(
        "glucose_entry/points",
        "data/live_transfer/singh_2020_fig4a_vehicle",
        "data/glucose_adaptation/sci_2025_corrected_24h",
        "data/glucose_adaptation/sci_2025_remaining",
        "data/survival/levy_2024_fig1b",
        "data/survival/ramirez_peinado_2013_fig1ab",
        "density/development",
    )
    for study in trial.STUDIES:
        z, p = trial.sample(tag, study, rtol=run.rtol)
        run.balance(study, z)
        for metric in dict.fromkeys(v["endpoint"] for v in p):
            vs = [v for v in p if v["endpoint"] == metric]
            pts = []
            for v in vs:
                a, t = v["arm"], v["time_h"]
                old = one(
                    "glucose_entry/points",
                    scenario="utilization",
                    endpoint=metric,
                    arm=a,
                    time_h=int(t),
                )
                if study == "feeding":
                    series, x, label = "72 h", int(a), f"{a} mM"
                elif study == "levy":
                    series, x, label = "48 h", int(a == "limited"), "Fed" if a == "fed" else "1 mM"
                else:
                    name = {"MC": "25 mM", "M2": "5.55 mM", "fed": "25 mM", "limited": "0 mM"}
                    series, x, label = name[a], t, f"{t:g} h"
                pts.append(
                    point(
                        series,
                        x,
                        label,
                        v["observed"],
                        v["predicted"],
                        old["predicted"],
                        width=v["halfwidth"],
                    )
                )
            key = {"levy": "pi", "ramirez": "pi_fit"}.get(metric, metric)
            detail = {
                "ramirez": "PI-positive events after switching media. These points calibrated loss.",
                "levy": "PI-positive events in the two separate glucose conditions.",
                "feeding": "Glucose is renewed every 16 h. Compare only the vehicle condition in each arm.",
                "counts": "The measured count in each arm at 24 h supplies its initial condition.",
            }
            unit = {"fold": "fold", "ratio": "ratio to 25 mM", "counts": "cells/mL"}.get(
                metric, "fraction"
            )
            run.measure(
                "support_" + key,
                pts,
                plot="line" if study in ("counts", "ramirez") else "dot",
                axis="Time (h)",
                mode="native" if study in ("levy", "ramirez") else "log2",
                unit=unit,
                uncertainty="Source SD" if study == "levy" else "Reading range",
                caption=detail[study],
            )
