"""Sustained 1% O₂, expression changes and measured medium use."""

from . import hypoxia_transfer as tr, hypoxia_lysate as lysate, hif_response as hif
from .ledger import one, subset
from .replay import point
from runs.hela import hypoxia


def trajectory(run, study, tag):
    """Always solve a new pair. Never use a stored dynamic prediction for the candidate."""
    if tag in ("full", "control", "entry", "onset", "hif", "direct_hif", "shared"):
        b, h = (hif.run(study, tag, o, run.rtol) for o in (hif.O2[study], 1))
    else:
        if study != "SILAC":
            raise ValueError(tag)
        b, h = (tr.simulate(study, tag, o, rtol=run.rtol)[0] for o in (19, 1))
    run.balance(study + " ambient", b)
    run.balance(study + " 1%", h)
    run.source("data/hypoxia/rna_24h")
    return tr.matched(study, tag, b, h)[0]


def rna(run, tag):
    from .onset_release import observations, OBS, TIMES

    z = trajectory(run, "GEO", tag)
    run.source(OBS, "data/hypoxia/rna_1h", "hif/wang_points", "hif/early_points")
    original = {
        (r["gene"], int(r["hours"])): float(r["predicted"])
        for r in subset("hif/wang_points", scenario="full")
    }
    y = observations()
    pairs = []
    for g in hypoxia.panel():
        for t in TIMES:
            r = next(r for r in z if r["gene"] == g and r["time_h"] == t)
            if y[g, t] is None:
                continue
            pairs.append(point(g, t, f"{t} h", y[g, t], r["mrna_ratio"], original[g, t]))
    group = [p for p in pairs if p.series in hypoxia.UPPER]
    other = [p for p in pairs if p.series not in hypoxia.UPPER]
    for k, points in (("hif_rna", group + other), ("hif_entry", group), ("hif_remainder", other)):
        run.measure(
            k,
            points,
            mode="log2",
            plot="line",
            axis="Hours in 1% oxygen",
            unit="RNA ratio",
            caption="Compare with normoxia. Each gene shares a control across time. The entry subset was selected after observing early residuals.",
        )
    y = {r["gene"]: float(r["fold"]) for r in subset("data/hypoxia/rna_1h", eligible=1)}
    p = []
    for r in z:
        if r["time_h"] != 1.0:
            continue
        g = r["gene"]
        ref = one("hif/early_points", scenario="full", gene=g)
        p.append(point("1 h", len(p), g, y[g], r["mrna_ratio"], ref["predicted"]))
    run.measure(
        "hif_early",
        p,
        mode="log2",
        plot="scatter",
        unit="RNA ratio",
        caption="20% modeled ambient comparison. The observed source uses nominal 21%. The 1 h data informed the response time.",
    )


def protein(run, tag):
    z = trajectory(run, "SILAC", tag)
    run.source(lysate.PATH, "data/hypoxia/bousquet_s1")
    selected = {
        r["gene"]: dict(fold=float(r["normalized_H_L"])) for r in subset("data/hypoxia/bousquet_s1")
    }
    for name, key in (
        ("available", "protein_oxygen"),
        ("both", "protein_both"),
        ("1", "protein_swap1"),
        ("2", "protein_swap2"),
        ("selected", "protein_regulated"),
    ):
        only = name == "selected"
        t = 72 if only else 48
        data = selected if only else lysate.observed(name)
        src = "hypoxia/" + ("regulated" if only else "lysate_" + name) + "_points"
        run.source(src)
        pts = []
        for r in z:
            g = r["gene"]
            if r["time_h"] != t or g not in data:
                continue
            baseline = one(src, scenario="control", gene=g)
            pts.append(
                point(f"{t} h", len(pts), g, data[g]["fold"], r["per_mass"], baseline["predicted"])
            )
        run.measure(
            key,
            pts,
            mode="log2",
            plot="scatter",
            unit="protein ratio",
            caption=(
                "Only regulated proteins are listed in the source table."
                if only
                else "Protein per unit mass under hypoxia relative to ambient. The diagonal represents agreement."
            ),
        )


def exchange(run, tag):
    from . import exchange_release, exchange as ex

    run.source(
        "data/exchange/liu_fig3_hela",
        "frozen/hypoxia/levels",
        "frozen/hypoxia/ratios",
        "data/hypoxia/rna_24h",
    )
    data = exchange_release.observations()
    by = {}
    for o in (21, 1):
        if tag in ("entry", "onset", "hif", "direct_hif", "shared"):
            rows = hif.run("Liu", tag, o, run.rtol)
            flux = hif.fluxes(tag, o, rows)
        else:
            rows, flux = tr.simulate("Liu", tag, o, rtol=run.rtol)
        run.balance(f"Liu {o}%", rows)
        by[o] = next(
            r for r in flux if r["basis"] == "mean" and r["start_h"] == 48 and r["end_h"] == 72
        )
    for name in ex.KEYS:
        ref = one("frozen/hypoxia/ratios", scenario="control", name=name)
        a, b = (float(data[o, name]["mean"]) for o in (1, 21))
        p, q = by[1][name], by[21][name]
        run.measure(
            "oxygen_" + name,
            [point("48–72 h", 0, "1% / 21%", a / b, p / q, ref["predicted"])],
            caption="Final 24 h interval with daily carbon renewal. The mean live count supplies the denominator.",
        )
        if name != "glutamine":
            ref = one(
                "frozen/hypoxia/levels",
                scenario="control",
                oxygen_percent=1,
                start_h=48,
                end_h=72,
                name=name,
                basis="mean",
            )
            run.measure(
                "hypoxia_" + name,
                [point("48–72 h", 0, "1% O₂", a, p, ref["predicted"], width=data[1, name]["sd"])],
                uncertainty="Source SD",
            )
