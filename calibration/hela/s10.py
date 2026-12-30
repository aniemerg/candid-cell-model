"""Read-only evaluation of two locked forecasts on Burtnyak SI Fig S10."""
import json
import math

import numpy as np

from .hung import ORIGINAL, REVISED
from .measures import DATA, OUT, digest, native, read, write

SOURCE = DATA/"transport"


def data():
    rows=[]
    for r in read(SOURCE/"s10_lcms.csv"):
        key = r["compartment"]+"_"+r["analyte"]+"_pmol"
        rows.append(dict(genotype=r["genotype"],dose_nm=float(r["added_Q_nM"]),
                         key=key,value=float(r["reported_pmol"]),block=r["compartment"],
                         uncertain=int(r["overlap"]),alt=None))
    for r in read(SOURCE/"s10_apb.csv"):
        # Omit 0 nM as a blank with no imported supply.
        if float(r["added_Q_nM"]):
            rows.append(dict(genotype="WT",dose_nm=float(r["added_Q_nM"]),
                             key="fraction_"+r["tRNA"], value=float(r["apparent_Q_fraction"]),
                             block="gel",uncertain=None,alt=float(r["stripe_as_G"])))
    return rows


def balances():
    """Visible moieties only. Missing signal is not assigned a reaction."""
    amounts={}
    for r in data():
        if r["block"]!="gel":
            amounts.setdefault((r["genotype"],r["dose_nm"]),{})[r["key"]]=r["value"]
    rows=[]
    for (genotype,dose), values in sorted(amounts.items()):
        measured=sum(values.values())
        remaining=values["medium_Q_pmol"]
        input_pmol=2*dose
        # Only under one-way import, no growth-dependent change of kinetics
        # except population, and equal recovery of each medium measurement.
        v=(input_pmol-remaining+348.*math.log(input_pmol/remaining)) if remaining<input_pmol else None
        rows.append(dict(genotype=genotype,dose_nm=dose, nominal_Q_pmol=input_pmol,
                         visible_pmol=measured, marker_count=len(values),
                         unassigned_difference_pmol=input_pmol-measured, medium_Q_fraction=remaining/input_pmol,
                         apparent_integrated_capacity_pmol=v,
                         keys="|".join(values)))
    return rows


def forecasts():
    first = json.loads((ORIGINAL/"settings.json").read_text())
    later = json.loads((REVISED/"settings.json").read_text())
    for revision,base,expected in (("original", ORIGINAL, first["frozen_sha256"]["s10.csv"]),
                                    ("after_Hung", REVISED, later["frozen"])):
        if digest(base/"s10.csv")!=expected:
            raise ValueError("Original prediction file changed")
        models={}
        for r in read(base/"s10.csv"):
            models.setdefault(r["scenario"],{})[r["genotype"],float(r["Q_nm"])] = r
        for name,grid in models.items():
            yield revision,name,grid


def score(output=OUT):
    targets=data()
    trace, scores, byform = [],[],[]
    for revision,name,grid in forecasts():
        joined=[]
        for r in targets:
            v=float(grid[r["genotype"],r["dose_nm"]][r["key"]])
            y = r["value"]
            record = dict(revision=revision,scenario=name,**r,predicted=v,error=v-y,
                          error_log2=math.log2(v/y) if v>0. and y>0. else None)
            joined.append(record)
        trace.extend(joined)
        for genotype in ("WT","SLC35F2_KO"):
            line=[r for r in joined if r["genotype"]==genotype]
            for group,items in (("block",scores),("key",byform)):
                for label in sorted(set(r[group] for r in line)):
                    sample=[r for r in line if r[group]==label]
                    p=np.array([r["predicted"] for r in sample])
                    y=np.array([r["value"] for r in sample])
                    positive=[abs(r["error_log2"]) for r in sample if r["error_log2"] is not None]
                    gel=sample[0]["block"]=="gel"
                    items.append(dict(
                        revision=revision,scenario=name,genotype=genotype,group=label,
                        units="fraction" if gel else "pmol",**native(p,y),
                        n_positive=len(positive), n_predicted_zero=int((p==0.).sum()),
                        positive_mae_log2=float(np.mean(positive)) if positive and not gel else None,
                        alt_stripe_mae=native(p,[r["alt"] for r in sample])["mae"] if gel else None))
    folder=output/"s10"
    write(folder/"scores.csv",scores)
    write(folder/"by_form.csv",byform)
    write(folder/"predictions.csv.gz",trace)
    write(folder/"visible_amounts.csv",balances())
    for r in scores:
        if r["scenario"] in ("primary","cellular_only"):
            print(r["revision"],r["genotype"],r["group"],r["n"],"MAE",round(r["mae"],4),r["units"])


if __name__=="__main__":
    score()
