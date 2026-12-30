"""Compare time courses, 48 h gel fractions and the reported pmol independently.

Leave both compounds, both species and all matching analytes out together
at one dose in the Burtnyak series. Historical Zhang curves are development
data in every fold. A printed 24 h His endpoint is a further diagnostic.
These reanalyses do not restore the status of a held-out experiment.
"""

from dataclasses import asdict
import json

import numpy as np

from .measures import DATA, OUT, digest, native, read, write, write_json
from .qdata import DOSES, TIMES, LABELS, assays
from .retention_grid import DOSE, individual, possibilities

T = DATA / "transport"


def parsed():
    records = []
    for form, num in (("q", 9), ("Q", 10)):
        for source, kind in (("apb", "gel"), ("lcms", "pmol")):
            for r in read(T / f"s{num}_{source}.csv"):
                dose = int(r[f"added_{form}_nM"])
                if dose == 0:
                    continue
                if kind == "gel":
                    field = "fraction_" + r["tRNA"]
                    observed = float(r["apparent_Q_fraction"])
                    label = "gel"
                else:
                    label = "medium" if r["compartment"].startswith("med") else "cytosol"
                    field = label + "_" + r["analyte"] + "_pmol"
                    observed = float(r["reported_pmol"])
                records.append(
                    dict(
                        form=form,
                        dose_nM=dose,
                        genotype=r["genotype"],
                        category=label,
                        readout=field,
                        observed=observed,
                    )
                )
    return records


def metric(group, pred, y):
    if group == "gel":
        return np.abs(pred - y)
    with np.errstate(divide="ignore", invalid="ignore"):
        error = np.abs(np.log2(np.maximum(0.0, pred) / y))
    # Treat a model zero for a measured positive as maximum discrepancy,
    # not a fabricated concentration under the detection limit.
    return np.minimum(4.0, error)


def series(folder):
    rows = read(folder / "pulses.csv.gz")
    n = len(read(folder / "parameters.csv"))
    p = np.empty((n, 2, 2, len(LABELS), len(TIMES) - 1))
    p.fill(np.nan)
    for r in rows:
        a = int(r["model"])
        b = int(r["common_import"])
        j = DOSES.index(int(r["dose_nM"]))
        t = list(TIMES).index(float(r["time_h"])) - 1
        p[a, b, j, :, t] = [float(r[k]) for k in LABELS]
    if not np.isfinite(p).all():
        raise ValueError("Missing early curve")
    return p


def score(folder=OUT / "retention_grid", output=OUT):
    setting = json.loads((folder / "scope.json").read_text())
    for f, k in (
        ("wells.csv.gz", "prediction"),
        ("parameters.csv", "parameter"),
        ("pulses.csv.gz", "pulse"),
    ):
        if setting[k + "_sha256"] != digest(folder / f):
            raise ValueError("Changed grid")
    candidates = possibilities()
    n = len(candidates)
    wells = read(folder / "wells.csv.gz")
    by_key = {
        (int(r["model"]), r["form"], int(r["dose_nM"])): r for r in wells if int(r["time_h"]) == 48
    }
    if n != setting["n"] or n * len(DOSE) * 2 != len(by_key):
        raise ValueError("Changed parameter set")
    pulse = series(folder)
    early = np.abs(pulse - assays().measured[:, :, 1:])
    hn = early[:, :, :, :2, :].mean(axis=(2, 3, 4))
    ea = early.mean(axis=(2, 3, 4))
    obs = parsed()
    records = [r for r in obs if r["genotype"] == "WT"]
    genotype = [r for r in obs if r["genotype"] != "WT"]
    pred = np.array(
        [
            [float(by_key[i, r["form"], r["dose_nM"]][r["readout"]]) for r in records]
            for i in range(n)
        ]
    )
    y = np.array([r["observed"] for r in records])
    methods = np.array([r["category"] for r in records])
    dose = np.array([r["dose_nM"] for r in records])
    form = np.array([r["form"] for r in records])
    errors = np.empty_like(pred)
    groups = ("gel", "cytosol", "medium")
    for key in groups:
        b = methods == key
        errors[:, b] = metric(key, pred[:, b], y[b])
    nominal = np.array([v.exposure == 1.0 for v in candidates])

    def means(train):
        return [errors[:, (methods == m) & train].mean(axis=1) for m in groups]

    def choose(train, common=True, half=False, kind="balanced"):
        gel, cyt, med = means(train)
        obj = gel / 0.10
        if kind == "balanced":
            obj = obj + ea[:, int(common)] / 0.10 + (cyt + med) / 2.0
        elif kind == "time":
            obj = obj + ea[:, int(common)] / 0.10
        elif kind != "gel":
            raise KeyError(kind)
        if not half:
            obj[~nominal] = np.inf
        return int(np.argmin(obj))

    universe = dose > 0
    regimes = dict(
        transfer=0,
        cell=1,
        common=(True, False, "balanced"),
        separate=(False, False, "balanced"),
        dose_uncertain=(False, True, "balanced"),
        gel_only=(False, False, "gel"),
        pulse_and_gel=(True, False, "time"),
    )
    whole = {}
    models = []
    matched = []
    full = []
    held = []
    for name, v in regimes.items():
        fixed = isinstance(v, int)
        indices = np.full(len(records), -1)
        for d in DOSE:
            i = v if fixed else choose(dose != d, *v)
            b = dose == d
            indices[b] = i
            held.append(dict(strategy=name, dose_nM=d, model=i, **asdict(candidates[i])))
        g = v if fixed else choose(universe, *v)
        whole[name] = g
        common = True if fixed else v[0]
        models.append(
            dict(
                strategy=name,
                model=g,
                **asdict(candidates[g]),
                early_HN=hn[g, int(common)],
                early_ALL=ea[g, int(common)],
                early_common_import=ea[g, 1],
            )
        )
        for mode, p in (
            ("full", pred[g]),
            ("omitted_dose", pred[indices, np.arange(len(indices))]),
        ):
            for j, entry in enumerate(records):
                matched.append(
                    dict(
                        mode=mode,
                        strategy=name,
                        model=g if mode == "full" else indices[j],
                        **entry,
                        predicted=p[j],
                        difference=p[j] - y[j],
                    )
                )
            for target in ("both", "q", "Q"):
                for key in groups:
                    b = (methods == key) & ((form == target) if target != "both" else universe)
                    r = p[b]
                    z = y[b]
                    positive = r > 0.0
                    full.append(
                        dict(
                            strategy=name,
                            mode=mode,
                            compound=target,
                            category=key,
                            **native(r, z),
                            model_zeros=int((~positive).sum()),
                            mean_abs_log2_positive=(
                                np.abs(np.log2(r[positive] / z[positive])).mean()
                                if key != "gel" and positive.any()
                                else None
                            ),
                            mean_capped=metric(key, r, z).mean(),
                        )
                    )
    # Strongly split the transition from the plateau, retaining high dose
    # LC-MS in development to expose poorly constrained low concentrations.
    blocks = []
    for name, v in regimes.items():
        for subset, cut in (("through_10", dose <= 10), ("25_plus", dose >= 25)):
            i = v if isinstance(v, int) else choose(~cut, *v)
            for key in groups:
                b = (methods == key) & cut
                blocks.append(
                    dict(
                        strategy=name,
                        block=subset,
                        model=i,
                        category=key,
                        **native(pred[i, b], y[b]),
                        mean_capped=errors[i, b].mean(),
                    )
                )
    # Reuse nothing from the printed 24 h His endpoint for selection in
    # this analysis. It had already been seen during the earlier S9 work.
    more = []
    apb = [
        r for r in read(T / "fig4_apb.csv") if r["competitor"] == "none" and int(r["added_nM"]) > 0
    ]
    count = []
    for name, i in whole.items():
        v = candidates[i]
        for r in apb:
            a = individual(v, r["added_form"], int(r["added_nM"]), r["genotype"], rtol=2e-8)[0]
            z = float(r["reported_His_Q_fraction"])
            more.append(
                dict(
                    strategy=name,
                    model=i,
                    compound=r["added_form"],
                    dose_nM=r["added_nM"],
                    genotype=r["genotype"],
                    observed=z,
                    predicted=a["fraction_His"],
                    error=a["fraction_His"] - z,
                )
            )
        for d in DOSE:
            for ligand in ("q", "Q"):
                source = by_key[i, ligand, d]
                new = individual(v, ligand, d, rtol=2.0e-9)[1]
                for r in records:
                    if r["form"] != ligand or r["dose_nM"] != d:
                        continue
                    key = r["readout"]
                    count.append(
                        dict(
                            strategy=name,
                            form=ligand,
                            dose_nM=d,
                            key=key,
                            difference=abs(float(source[key]) - new[key]),
                            well_error_pmol=new["well_error_pmol"],
                        )
                    )
    ko = []
    for name, i in whole.items():
        for r in genotype:
            z = individual(candidates[i], r["form"], r["dose_nM"], r["genotype"], rtol=2.0e-8)[1]
            ko.append(dict(strategy=name, **r, predicted=z[r["readout"]]))
    selection = []
    gel, cyt, med = means(universe)
    for i in range(n):
        selection.append(
            dict(
                model=i,
                early_HN=hn[i, 1],
                early_HN_separate=hn[i, 0],
                early_all=ea[i, 1],
                early_all_separate=ea[i, 0],
                gel=gel[i],
                cyt_capped_log2=cyt[i],
                medium_capped_log2=med[i],
            )
        )
    out = output / "retention_score"
    for key, r in (
        ("selection", models),
        ("omitted", held),
        ("scores", full),
        ("matched", matched),
        ("blocked", blocks),
        ("his_24h", more),
        ("knockout", ko),
        ("candidates", selection),
        ("resolution", count),
    ):
        write(out / (key + ".csv"), r)
    write_json(
        out / "rules.json",
        dict(
            status="Exploratory reanalysis. Numerical outcomes and direction were already known.",
            group="Remove a nominal concentration from both S9 and S10, all tRNAs and analytes at once. "
            "Zhang, and the Hung-derived count and Q kinase, are always development. "
            "The two blocks instead omit either all ≤10 or all ≥25 nM.",
            loss="WT. Equal weight to early and late mean absolute fraction errors divided by 0.10 "
            "and to a composite chemical error. The latter averages whole-well and extract "
            "mean absolute log2 error, capped at four per observation, with model zeros assigned "
            "four. This choice trades 10 percentage points against a two-fold discrepancy. "
            "Report each error separately. It is neither a fitted likelihood nor a cell score.",
            roles="transfer and cell reuse historical constants, common enforces one per-cell capacity "
            "and separate uses distinct preparations. dose_uncertain also permits half the "
            "nominal available q. No correction of measured concentrations. The two alternative "
            "criteria omit either the chemical errors or all non-gel errors. First minimum wins.",
            scoring="No credit for imposed zero-dose start, no credit or penalty for unplotted analytes. "
            "24 h controls and SLC35F2 knockout are diagnostics with full-data parameter values. "
            "Reported positive log errors exclude structural zeros, which are counted explicitly.",
            max_fraction_resolution=max(r["difference"] for r in count if "fraction" in r["key"]),
            max_pmol_resolution=max(r["difference"] for r in count if "pmol" in r["key"]),
            max_well_error=max(abs(r["well_error_pmol"]) for r in count),
        ),
    )
    for v in models:
        key = v["strategy"]
        values = [
            r["mean_capped"]
            for r in full
            if r["strategy"] == key and r["mode"] == "omitted_dose" and r["compound"] == "both"
        ]
        print(
            key, v["model"], *(round(float(x), 4) for x in (v["early_HN"], v["early_ALL"], *values))
        )


if __name__ == "__main__":
    score()
