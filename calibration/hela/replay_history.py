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


def routes(run, tag):
    carrier(run, tag, by_form=True)


def carrier(run, tag, *, by_form=False):
    """Use the same two forms, matched knockout and WT dose schedule for every law."""
    from itertools import groupby
    from . import q_surface as q, q_recovery as recovery
    from .ledger import subset

    run.source(
        "data/zhang/measurements",
        "data/transport/s9_apb",
        "data/transport/s9_lcms",
        "data/transport/s10_apb",
        "data/transport/s10_lcms",
        "q_surface/points",
        "q_recovery/points",
    )
    law = "constant" if tag == "shared" else tag
    if getattr(run, "surface_law", None) != law:
        run.surface_profiles = q.trial(law, rtol=run.rtol)
        run.surface_law = law
    z, records, timing = run.surface_profiles
    wild = {
        (r["form"], r["dose_nM"]): r for r in z if r["study"] == "burtnyak" and r["time_h"] == 48
    }
    by, contrast = ({}, []) if by_form else recovery.protocols(law, wild=wild, rtol=run.rtol)
    for key, block in groupby(z, key=lambda r: (r["study"], r["form"], r["dose_nM"])):
        run.balance(f"{key[0]} · {key[1]} · {key[2]} nM", list(block))
    for (form, d, g), v in by.items():
        if g == recovery.KO:
            run.balance(f"KO · {form} · {d} nM · 48 h", [v])

    def index(r):
        return r["form"], float(r["dose_nM"]), float(r["time_h"]), r["readout"]

    reference_path = "q_specific/points" if by_form else "q_surface/points"
    run.source(reference_path)
    reference = {index(r): r["predicted"] for r in subset(reference_path, scenario="constant")}
    groups = {k: [] for k in ("pulse", "asn", "gel", "medium", "cytosol")}
    for r in records:
        key = r["category"]
        form, d, t, name = index(r)
        if key == "pulse":
            series = f"{name.removeprefix('fraction_')} · {d:g} nM"
            x, label = t, f"{t:g} h"
        else:
            species = name.split("_")[1]
            series = f"{form} supplied · {species}"
            x, label = d, f"{d:g} nM"
        v = point(
            series,
            x,
            label,
            r["observed"],
            r["predicted"],
            reference[index(r)],
            width=0.0005 if key == "pulse" else None,
        )
        groups[key].append(v)
        if key == "pulse" and d == 10 and name == "fraction_Asn":
            groups["asn"].append(v)
    if by_form:
        run.measure(
            "routes_pulse_base",
            groups["pulse"],
            plot="line",
            axis="Hours after q addition",
            uncertainty="Reading range",
            caption="Same 72 post-dose observations as the surface comparison. Time zero provides the initial state.",
        )
        for k in ("gel", "cytosol", "medium"):
            for form, code in (("q", "base"), ("Q", "nucleoside")):
                pts = [p for p in groups[k] if p.series.startswith(form + " supplied")]
                run.measure(
                    f"routes_{k}_{code}",
                    pts,
                    caption="Wild type at 48 h. q denotes free queuine and Q the nucleoside. The measurement series identifies the product.",
                )
        return
    for key, pts in groups.items():
        early = key in ("pulse", "asn")
        run.measure(
            "surface_" + key,
            pts,
            plot="line" if early else "dot",
            axis="Hours after q addition" if early else "Starting dose (nM)",
            uncertainty="Reading range" if early else "",
            caption="All measured starts are inputs. Only post-dose samples appear here."
            if early
            else "Wild type at 48 h. Lowercase q denotes the base and uppercase Q the nucleoside. Select an analyte to see each dose series.",
        )
    run.scores["surface_pulse"]["crossings"] = [
        dict(
            label=f"{r['gene']} · {r['dose_nM']:g} nM",
            observed_h=r["observed_h"],
            predicted_h=r["predicted_h"],
            error_h=r["error_h"],
        )
        for r in timing
    ]
    ref = {
        (r["form"], float(r["dose_nM"])): r
        for r in subset("q_recovery/points", scenario="constant", cells0="543243.1955")
    }
    for form, code in (("q", "base"), ("Q", "nucleoside")):
        for label, name in (("ratio", "ratio"), ("cytosol", "cyt_difference_pmol")):
            pts = []
            for r in contrast:
                if r["form"] != form or r["observed_" + name] is None:
                    continue
                d = r["dose_nM"]
                pts.append(
                    point(
                        f"{form} supplied",
                        d,
                        f"{d:g} nM",
                        r["observed_" + name],
                        r["predicted_" + name],
                        ref[form, d]["predicted_" + name],
                    )
                )
            run.measure(
                f"recovery_{code}_{label}",
                pts,
                caption="Same dose and molecular species in both genotypes. The knockout retains low-affinity base transport.",
            )
