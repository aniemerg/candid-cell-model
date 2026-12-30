"""Score the released volume histograms as distributions, one vote per repeat."""
from collections import defaultdict
import json

import numpy as np

from .measures import digest,OUT,read,write
from .wet_mass import AXIS,LOCK,LIMITS,SOURCE,bins,summaries


def observed(part):
    name={"development":"1_6","transfer":"7_8"}[part]
    rows=read(SOURCE/("coulter_2024_repeats_"+name+".csv.gz"))
    x=bins()
    labels=sorted({int(r["repeat"]) for r in rows})
    if labels!=list(range(1,7) if part=="development" else (7,8)):
        raise ValueError("Unexpected split")
    for label in labels:
        data=[r for r in rows if int(r["repeat"])==label]
        if [float(r["wet_mass_ng_axis"]) for r in data]!=x.tolist():
            raise ValueError("Unknown source axis")
        w=np.array([float(r["normalized_counts"]) for r in data])
        if not (np.isfinite(w).all() and np.min(w)>=0. and np.sum(w)>0.):
            raise ValueError("Histogram must contain nonnegative heights with positive total")
        yield label,w/w.sum()


def frozen(folder=LOCK):
    settings=json.loads((folder/"settings.json").read_text())
    if (digest(folder/"prediction.csv")!=settings["prediction_sha256"]
        or digest(AXIS)!=settings["axis_sha256"]):
        raise ValueError("Prediction or axis changed")
    rows=read(folder/"prediction.csv")
    for model in dict.fromkeys(r["model"] for r in rows):
        values=[r for r in rows if r["model"]==model]
        x=np.array([float(r["wet_mass_ng"]) for r in values])
        p=np.array([float(r["probability"]) for r in values])
        if not np.allclose(x,bins()) or abs(p.sum()-1.)>1.e-7:
            raise ValueError("Unmatched forecast")
        yield model,p/p.sum()


def compare(x,p,y):
    # 1-Wasserstein is the integral of the absolute difference in CDFs.
    d=np.abs((p-y).cumsum())
    error=dict(W1_ng=float(d[:-1]@np.diff(x)),KS=float(d.max()),
               total_variation=float(np.abs(p-y).sum()/2.))
    pm,ym=summaries(x,p),summaries(x,y)
    return {**error,**{name+"_bias":pm[name]-v for name,v in ym.items()}}


def compare_all(part,curves,folder):
    x=bins()
    score,summary,aggregate,joined=[],[],[],[]
    for repeat,p in observed(part):
        density=p*np.gradient(x)
        density/=density.sum()
        outside=(x<LIMITS[0])|(x>LIMITS[1])
        summary.append(dict(repeat=repeat,**summaries(x,p),outside_window=p[outside].sum(),
                            mean_as_density_ng=density@x))
        joined.extend(dict(repeat=repeat,wet_mass_ng=u,probability=v) for u,v in zip(x,p,strict=True))
        for name,q in curves.items():
            score.append(dict(repeat=repeat,model=name,**compare(x,q,p),
                              W1_as_density_ng=compare(x,q,density)["W1_ng"]))
    for model in curves:
        records=[r for r in score if r["model"]==model]
        aggregate.append(dict(model=model,repeats=len(records),**{
            name:np.mean([abs(r[name]) for r in records]) for name in
            ("W1_ng","KS","total_variation","W1_as_density_ng")},
            **{label.replace("_bias","_mae"):np.mean([abs(r[label]) for r in records])
               for label in records[0] if label.endswith("_bias")}))
    write(folder/"observed.csv",joined)
    write(folder/"moments.csv",summary)
    write(folder/"scores.csv",score)
    write(folder/"average.csv",aggregate)
    for r in aggregate:
        print(r["model"],round(r["W1_ng"],4),round(r["KS"],3),round(r["cv_mae"],4))


if __name__=="__main__":
    compare_all("development",dict(frozen()),OUT/"wet_mass")
