"""Age-conditioned fluorescence as a check on balanced protein accumulation."""
import json
import math

import numpy as np

from .measures import DATA,FROZEN,OUT,digest,read,write,write_json,native

ROOT=DATA/"size"
LOCK=FROZEN/"size"


def prepare(path):
    original=read(path)
    a=np.array([float(r["frame"]) for r in original])
    protein=np.array([float(r["protein_au"]) for r in original])
    ok=np.isfinite(a)&np.isfinite(protein)&(protein>0.)
    used=ok & (a>0.) & (a<100.) & (a%10!=0.)
    summary=dict(source=len(a),missing_nonpositive=int((~ok).sum()),used=int(used.sum()),
                 boundaries=int((ok&(a%10==0.)&(a>=0.)&(a<=100.)).sum()),
                 outside=int((ok&((a<0.)|(a>100.))).sum()))
    bins=[]
    for b in range(10):
        match=used&(a>10*b)&(a<10*(b+1))
        if not np.any(match):
            continue
        y=protein[match]
        sd=np.std(y,ddof=1)
        bins.append(dict(bin=b+1,age_h=a[match].mean()/4.,n=len(y),mean_au=y.mean(),
                         median_au=float(np.median(y)),sem_au=sd/math.sqrt(len(y)),cv=sd/y.mean(),
                         log_sd=np.std(np.log(y),ddof=1)))
    if not bins or bins[0]["bin"]!=1:
        raise ValueError("Missing normalization bin")
    return [dict(**r,relative_mean=r["mean_au"]/bins[0]["mean_au"],
                 relative_median=r["median_au"]/bins[0]["median_au"]) for r in bins],summary


def challenges(predictions,observations):
    models={}
    for r in predictions:
        models.setdefault(r["model"],{})[int(r["bin"])]=r
    rows,summary=[],[]
    for model,grid in models.items():
        matched=[]
        for r in observations:
            pred=grid[r["bin"]]
            joined=dict(model=model,**r)
            for key in ("relative_mean","relative_median","cv","log_sd"):
                v=float(pred["predicted_"+key if key in ("cv","log_sd") else key])
                joined["forecast_"+key]=v
                joined[key+"_error"]=v/r[key]-1.
            rows.append(joined)
            if r["bin"]>1:
                matched.append(joined)
        def mean_abs_error(key):
            return float(np.mean([abs(r[key+"_error"]) for r in matched]))
        p=np.array([r["forecast_relative_mean"] for r in matched])
        y=np.array([r["relative_mean"] for r in matched])
        summary.append(dict(model=model,**native(p,y),mean_mape=mean_abs_error("relative_mean"),
                            median_mape=mean_abs_error("relative_median"),
                            mean_mape_50plus=np.mean([abs(r["relative_mean_error"]) for r in matched
                                                     if r["n"]>=50]),
                            cv_mae=np.mean([abs(r["forecast_cv"]-r["cv"]) for r in matched]),
                            final_relative_mean=matched[-1]["forecast_relative_mean"]))
    return rows,summary


def release(output=OUT):
    cfg=json.loads((LOCK/"settings.json").read_text())
    if cfg["forecast_sha256"]!=digest(LOCK/"age.csv"):
        raise ValueError("Forecast changed")
    observed,counts=prepare(ROOT/"hela_age.csv.gz")
    rows,scores=challenges(read(LOCK/"age.csv"),observed)
    write(output/"size/observed.csv",observed)
    write_json(output/"size/eligibility.json",counts)
    write(output/"size/matched.csv",rows)
    write(output/"size/scores.csv",scores)
    print(counts)
    for row in scores:
        print(row["model"],round(row["mean_mape"],5),round(row["cv_mae"],5))


if __name__=="__main__":
    release()
