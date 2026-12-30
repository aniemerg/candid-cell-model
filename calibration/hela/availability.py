"""Confront absolute cellular amounts with a finite medium and tRNA occupancy.

All of Burtnyak S9 and the untreated points of Fig 4D/E are development
measurements. Use q only for choosing a q kinetic scenario. All cases
predict identical rows. Change one parameter at a time, then evaluate
a small two-dimensional grid. Hold out entire initial doses, pooling
neither genotypes nor target types into unweighted point counts.
"""
from dataclasses import asdict, replace
import math
import numpy as np

from runs.hela.context import Context
from runs.hela.salvage import Exposure, Salvage, solve
from .measures import DATA, OUT, read, write, write_json, native

SOURCE = DATA/"transport"
BASE = Salvage()


def observations():
    targets = []
    for r in read(SOURCE/"s9_lcms.csv"):
        compartment, form = r["compartment"], r["analyte"]
        key = ("medium" if compartment == "media" else "cytosol") + "_"+form+"_pmol"
        block = "medium" if compartment=="media" else "extract"
        targets.append(dict(figure=r["figure"], genotype=r["genotype"], form="q",
                            dose_nm=int(r["added_q_nM"]), hours=48, key=key,
                            block=block if form=="q" else "recycled",
                            observed=float(r["reported_pmol"])))
    for r in read(SOURCE/"s9_apb.csv"):
        # Starting zeros serve as conditions, not predictions.
        if int(r["added_q_nM"]):
            targets.append(dict(figure=r["figure"], genotype=r["genotype"], form="q",
                                dose_nm=int(r["added_q_nM"]), hours=48,
                                key="fraction_"+r["tRNA"], block="gel",
                                observed=float(r["apparent_Q_fraction"])))
    for r in read(SOURCE/"fig4_apb.csv"):
        if r["competitor"] == "none" and int(r["added_nM"]):
            targets.append(dict(figure=r["figure"], genotype=r["genotype"], form=r["added_form"],
                                dose_nm=int(r["added_nM"]), hours=24, key="fraction_His",
                                block="gel" if r["added_form"]=="q" else "nucleoside_24h",
                                observed=float(r["reported_His_Q_fraction"])))
    return targets


def series(kinetics, targets, *, count=250000., volume=2., doubling=24.67,
           rtol=2e-6, method="LSODA"):
    cache = {}
    result = []
    for r in targets:
        g, f, d = r["genotype"], r["form"], r["dose_nm"]
        key = g,f,d
        if key not in cache:
            c = Context(doubling_h=doubling)
            w = Exposure(d if f=="q" else 0, d if f=="Q" else 0, g, count, volume, c)
            cache[key] = {o["time_h"]: o for o in solve(w, [24.,48.], kinetics,
                                                         rtol=rtol, method=method)}
        result.append(cache[key][r["hours"]][r["key"]])
    return np.asarray(result)


def grid(full=True):
    yield "transfer", BASE
    scales = (.03,.05,.08,.12,.18,.25,.4,.63,1.,1.6)
    for scale in scales:
        if scale != 1.:
            yield "uptake", replace(BASE, capacity_scale=scale)
    for k in (.01,.03,.1,.18,.32,.56,1.,1.8,3.2,5.6,10.,18.,32.,56.,100.):
        yield "export", replace(BASE, q_export_h=k)
        yield "unrecovered", replace(BASE, q_unrecovered_h=k)
        yield "feedback", replace(BASE, feedback_inv_uM=k)
    if full:
        for a in scales[:-1]:
            for k in (.03,.1,.3,.6,1.,2.,3.,6.,10.,20.,30.,60.):
                yield "uptake_export", replace(BASE, capacity_scale=a, q_export_h=k)
                yield "uptake_feedback", replace(BASE, capacity_scale=a, feedback_inv_uM=k)


def block_scores(y, pred, block, dose, held=None, *, media_scale=1.):
    """One gel error of 0.2 and one twofold amount error each cost one unit.

    These weights are a design choice for comparing whole scenarios only.
    Always report the individual readouts. q-derived Q and QMP are kept as
    diagnostic predictions independent of this objective function.
    """
    output = {}
    mask = np.ones(len(y), dtype=bool) if held is None else dose!=held
    for b in ("gel", "medium", "extract"):
        use = mask & (block==b)
        if b=="gel":
            err = pred[:,use]-y[use]
        else:
            scale = media_scale if b=="medium" else 1.
            if np.any(pred[:,use]<=0):
                raise ValueError("Nonpositive predictions cannot be log scored here")
            err = np.log2(scale * pred[:,use]/y[use])
        output[b] = np.abs(err).mean(axis=1)
    output["loss"] = (output["gel"]/.2 + output["medium"] + output["extract"])/3.
    return output


def explore(output=OUT, *, full=True):
    folder = output/"availability"
    targets = observations()
    y = np.array([r["observed"] for r in targets])
    block = np.array([r["block"] for r in targets])
    doses = np.array([r["dose_nm"] for r in targets])
    # Do not use any Q input condition to select a model.
    use = np.array([r["form"]=="q" for r in targets])
    train = [r for r in targets if r["form"]=="q"]
    models = list(grid(full))
    preds = np.array([series(k, train) for _,k in models])
    groups = list(dict.fromkeys(label for label,k in models))
    labels = np.array([label for label,k in models])
    settings = [(asdict(k)) for _,k in models]
    scores = block_scores(y[use], preds, block[use], doses[use])
    write(folder/"grid.csv", [dict(family=label, id=i, **settings[i],
                                  **{b:v[i] for b,v in scores.items()})
                              for i,(label,k) in enumerate(models)])
    rows, selected, estimates, predictions = [], {}, [], []
    for group in groups:
        allow = labels==group
        i = int(np.argmin(np.where(allow, scores["loss"], np.inf)))
        selected[group] = settings[i]
        for scale in (1., .5):
            # The half-scale alternative affects only medium measurements.
            cv = np.empty(len(train))
            for dose in np.unique(doses[use]):
                held = doses[use]==dose
                costs = block_scores(y[use], preds, block[use], doses[use], dose, media_scale=scale)
                j = int(np.argmin(np.where(allow, costs["loss"], np.inf)))
                cv[held] = preds[j,held]
                estimates.append(dict(family=group, medium_scale=scale, omitted_dose_nm=dose,
                                      id=j, **settings[j]))
            score = block_scores(y[use], cv[None,:], block[use], doses[use], media_scale=scale)
            rows.append(dict(family=group, medium_scale=scale, fit_id=i,
                             gel_mae=score["gel"][0], medium_mae_log2=score["medium"][0],
                             extract_mae_log2=score["extract"][0], design_loss=score["loss"][0]))
            if scale==1.:
                for r,v in zip(train,cv,strict=True):
                    predictions.append(dict(family=group, evaluation="omitted_q_dose", **r, predicted=v))
        final = series(models[i][1], targets, rtol=5e-9)
        for r,v in zip(targets,final,strict=True):
            predictions.append(dict(family=group, evaluation="full_q_fit", **r, predicted=v))
        print(group, i, "MAE gel / log2 medium / log2 extract, omitted doses",
              *(round(rows[-2][key],4) for key in ("gel_mae","medium_mae_log2","extract_mae_log2")),
              flush=True)
    write(folder/"omissions.csv", estimates)
    write(folder/"comparisons.csv", rows)
    write(folder/"predictions.csv", predictions)
    write_json(folder/"scenarios.json", selected)


if __name__=="__main__":
    explore()
