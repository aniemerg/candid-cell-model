"""Score a HeLa footprint contrast, then recalibrate one physical parameter.

A new dose-response curve is not identified by a single chronic contrast.
Keep the rate ratio fixed at 1.6. Estimate only the share of baseline time
in the Q-sensitive step. The rescue comparison reuses the same SF reference.
"""
import argparse
import json
import math
from itertools import product

import numpy as np
from scipy.optimize import minimize_scalar

from runs.hela.decoding import PAIRS, TARGETS, REST, contrast
from .measures import DATA, OUT, FROZEN, read, write, write_json, digest, native

OLD = FROZEN/"decoding"
REV = FROZEN/"dwell"
PRIMARY = DATA/"decoding/primary.csv"
RESCUE = DATA/"decoding/rescue.csv"
HN = list(PAIRS["His"] + PAIRS["Asn"])
ALL = list(TARGETS)
SUBSETS = {"His_Asn": HN, "all": ALL, "Asp_Tyr": ALL[4:]}
SETTINGS = json.loads((OLD/"settings.json").read_text())


def observed(condition, i=None, j=None):
    """Contrast log2 SF vs treatment. Replicates have equal weight within group."""
    sf = {r["codon"]:r for r in read(PRIMARY)}
    sup = sf if condition=="SFq" else {r["codon"]:r for r in read(RESCUE)}
    def logmean(row, name, which):
        values = [float(row[f"{name}_rep{k}"]) for k in ([1,2] if which is None else [which])]
        if min(values)<=0 or not np.all(np.isfinite(values)):
            raise ValueError("Positive occupancies needed")
        return float(np.log2(values).mean())
    raw = {c:logmean(sf[c],"SF",i)-logmean(sup[c],condition,j) for c in ALL+REST}
    offset = float(np.mean([raw[c] for c in REST]))
    return {c:raw[c]-offset for c in ALL+REST}, offset


def pair_values(values):
    return {g:values[c]-values[u] for g,(c,u) in PAIRS.items()}


def original(condition):
    results = {}
    for r in read(OLD/"codons.csv"):
        if r["supplement"]==condition:
            results.setdefault(r["model"], {})[r["codon"]]=float(r["log2_SF_over_supp"])
    return results


def vector(means, keys):
    return np.array([means[c] for c in keys])


def evaluate(condition, estimates, folder):
    rows, pairs, score, uncertainty = [], [], [], []
    y, offset = observed(condition)
    observed_pairs = pair_values(y)
    replicate_controls = []
    for i,j in product((1,2),repeat=2):
        change, _ = observed(condition,i,j)
        replicate_controls.append(change)
        for model,pred in estimates.items():
            for subset, keys in SUBSETS.items():
                uncertainty.append(dict(SF=i, supplement=j, model=model, subset=subset,
                                        **native(vector(pred,keys), vector(change,keys))))
    for model,pred in estimates.items():
        for c in ALL:
            sensitivity = [m[c] for m in replicate_controls]
            rows.append(dict(codon=c, family=TARGETS[c], model=model, log2_control_shift=offset,
                             raw_log2=y[c]+offset, observed_log2=y[c], predicted_log2=pred[c],
                             observed_dwell=2.**y[c], predicted_dwell=2.**pred[c],
                             sensitivity_min=min(sensitivity), sensitivity_max=max(sensitivity)))
        for subset, keys in SUBSETS.items():
            p = vector(pred,keys)
            truth = vector(y,keys)
            score.append(dict(model=model, subset=subset, **native(p, truth),
                              raw_mae=native(p, truth+offset)["mae"],
                              residual_geomean_fold=2.**float(np.abs(p-truth).mean())))
        pairs_hat = pair_values(pred)
        for gene,d in pairs_hat.items():
            z = observed_pairs[gene]
            pairs.append(dict(model=model, tRNA=gene, predicted_log2=d, observed_log2=z,
                              relative_dwell=2.**z, predicted_relative_dwell=2.**d,
                              relative_speed=2.**-z, predicted_relative_speed=2.**-d))
        score.append(dict(model=model, subset="C_over_U",
                          **native(vector(pairs_hat,PAIRS),vector(observed_pairs,PAIRS)),
                          raw_mae=None, residual_geomean_fold=None))
    write(folder/"codons.csv", rows)
    write(folder/"pairs.csv", pairs)
    write(folder/"scores.csv", score)
    write(folder/"replicate_sensitivity.csv", uncertainty)
    write(folder/"other_sense_codons.csv",
          [dict(codon=c, log2_change=y[c]+offset, centered_log2=y[c]) for c in REST])
    for r in score:
        if r["subset"]=="His_Asn":
            print(condition, r["model"], f"H/N MAE {r['mae']:.4f} log2")
    return y


def mechanistic(condition, share):
    f = SETTINGS["fractions"]
    return {c:contrast(c, f["SF"], f[condition], "common", share) for c in ALL}


def fit_share(development, keys):
    """An effective share, conditional on modification and the fixed ratio."""
    def loss(s):
        p = mechanistic("SFq",s)
        return float(sum((p[c]-development[c])**2 for c in keys))
    estimate = minimize_scalar(loss, method="bounded", bounds=(0.,1.),
                               options=dict(xatol=1e-12))
    return min((estimate.x,0.,1.), key=loss)


def revise(folder=REV, output=OUT):
    y = evaluate("SFq", original("SFq"), output/"decoding/SFq")
    share = fit_share(y,HN)
    all_share = fit_share(y,ALL)
    # One shared onset time and one assumed rate ratio imply that treatment
    # duration alone cannot distinguish the two chronic states.
    revised = dict(HN_share=mechanistic("SFqR",share),
                   eight_share=mechanistic("SFqR",all_share),
                   # Two descriptive, saturated carry-forward baselines.
                   SFq_carry_forward={c:y[c] for c in ALL},
                   SFq_family_mean={c:np.mean([y[x] for x in PAIRS[TARGETS[c]]]) for c in ALL})
    leave_out = []
    for gene, pair in PAIRS.items():
        for source, keys in (("eight",ALL),("HN",HN)):
            train = [c for c in keys if c not in pair]
            s = fit_share(y, train)
            p = mechanistic("SFq",s)
            leave_out.append(dict(training=source, held_family=gene, estimated_share=s,
                                  **native(vector(p,pair), vector(y,pair))))
    write(output/"decoding/SFq/family_omission.csv",leave_out)
    write(folder/"rescue.csv",
          [dict(model=name, codon=c, tRNA=TARGETS[c], log2_SF_over_SFqR=v, SF_over_SFqR=2.**v)
           for name,values in revised.items() for c,v in values.items()])
    sensitivity = [fit_share(observed("SFq",i,j)[0],HN) for i,j in product((1,2),repeat=2)]
    write_json(folder/"settings.json",dict(
        model="HN_share", estimated_HN_share=share, estimated_all_share=all_share,
        min_HN_single_pair=min(sensitivity), max_HN_single_pair=max(sensitivity),
        fixed_speed_ratio=1.6, source=digest(PRIMARY),
        target="Previously unused SFqR, 15 days of rescue after 30 in SF. SF reused.",
        endpoint="MAE of centered log2 SF/SFqR across His+Asn. Same controls as SFq.",
        comparison="SC03_HN, no_change, full-supplement carry forward, all-family sensitivity.",
        caveat="Use a relative footprint proxy only. No acute speed or whole-cell output inferred."))
    print("HN share",share,"eight share",all_share)


def release(folder=REV, output=OUT):
    settings = json.loads((folder/"settings.json").read_text())
    if digest(PRIMARY)!=settings["source"]:
        raise ValueError("Primary data differ from revision")
    forecast = original("SFqR")
    for r in read(folder/"rescue.csv"):
        forecast.setdefault(r["model"],{})[r["codon"]] = float(r["log2_SF_over_SFqR"])
    y = evaluate("SFqR",forecast,output/"decoding/SFqR")
    earlier, _ = observed("SFq")
    write(output/"decoding/SFqR/without_common_reference.csv", [
        dict(codon=c, tRNA=TARGETS[c], observed_log2_SFq_over_SFqR=y[c]-earlier[c],
             predicted_log2_SFq_over_SFqR=mechanistic("SFqR",settings["estimated_HN_share"])[c]-
                                         mechanistic("SFq",settings["estimated_HN_share"])[c])
        for c in ALL])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=("development","release"))
    args=parser.parse_args()
    (revise if args.stage=="development" else release)()
