"""Score the other same-study age profiles without duplicating training cells."""
from collections import defaultdict
import json

import numpy as np

from .measures import OUT, digest, read, write, write_json
from .size_release import ROOT
from .size_transfer import PRED, FRAME_MIN


def populations():
    by=defaultdict(list)
    for row in read(ROOT/"hela_replicates.csv.gz"):
        by[int(row["experiment"])].append(row)
    counts,observations=[],[]
    for exp,rows in sorted(by.items()):
        # Only whole frames are present. Test exact integer-minute edges.
        mins=np.array([float(r["frame_min"]) for r in rows])
        frame=np.array([float(r["frame"]) for r in rows])
        if not np.all(mins==FRAME_MIN[exp-1]) or np.any(frame!=np.floor(frame)):
            raise ValueError("Unexpected frame convention")
        time=(mins*frame).astype(int)
        signal=np.array([float(r["protein_au"]) for r in rows])
        valid=(signal>0.)&np.isfinite(signal)
        in_range=valid&(time>=0)&(time<=1500)
        use=in_range&(time%150!=0)
        counts.append(dict(experiment=exp,source=len(rows),used=int(use.sum()),
                           invalid=int((~valid).sum()),outside=int((valid&~in_range).sum()),
                           boundary=int((in_range&~use).sum()),duplicate=int(exp==3)))
        ref=signal[use&(time<150)].mean()
        for i in range(10):
            select=use&(time//150==i)
            y=signal[select]
            if len(y)<2:
                raise ValueError(f"Insufficient data for CV in experiment {exp} bin {i+1}")
            observations.append(dict(experiment=exp,bin=i+1,duplicate=int(exp==3),n=len(y),
                                     age_h=time[select].mean()/60.,mean_au=y.mean(),
                                     relative_mean=y.mean()/ref,cv=y.std(ddof=1)/y.mean()))
    return counts,observations


def release(output=OUT):
    settings=json.loads((PRED/"settings.json").read_text())
    if digest(PRED/"prediction.csv")!=settings["prediction_sha256"]:
        raise ValueError("Prediction changed")
    counts,obs=populations()
    table={(r["experiment"],r["bin"]):r for r in obs}
    scores,contrasts=[],[]
    groups=defaultdict(list)
    for p in read(PRED/"prediction.csv"):
        r=table[int(p["experiment"]),int(p["bin"])]
        merged=dict(**r,model=p["model"],predicted_mean=float(p["relative_mean"]),
                    predicted_cv=float(p["cv"]),error_fraction=float(p["relative_mean"])/r["relative_mean"]-1.,
                    cv_residual=float(p["cv"])-r["cv"])
        contrasts.append(merged)
        if r["bin"]>1:
            groups[r["experiment"],p["model"]].append(merged)
    for (exp,model),rows in groups.items():
        for floor in (0,50):
            selected=[r for r in rows if r["n"]>=floor]
            if not selected:
                continue
            scores.append(dict(experiment=exp,model=model,min_n=floor,duplicate=int(exp==3),
                               bins=len(selected),mean_mape=np.mean([abs(r["error_fraction"]) for r in selected]),
                               mean_bias=np.mean([r["error_fraction"] for r in selected]),
                               cv_mae=np.mean([abs(r["cv_residual"]) for r in selected])))
    aggregate=[]
    for model in dict.fromkeys(r["model"] for r in scores):
        for floor in (0,50):
            keep=[r for r in scores if not r["duplicate"] and r["model"]==model and r["min_n"]==floor]
            aggregate.append(dict(model=model,min_n=floor,experiments=len(keep),
                mean_mape=np.mean([r["mean_mape"] for r in keep]),
                mean_bias=np.mean([r["mean_bias"] for r in keep]),
                cv_mae=np.mean([r["cv_mae"] for r in keep])))
    folder=output/"size_transfer"
    for name,records in (("eligibility",counts),("observed",obs),("matched",contrasts),
                         ("scores",scores),("average",aggregate)):
        write(folder/(name+".csv"),records)
    write_json(folder/"design.json",dict(overlap="Experiment 3 duplicates Figure 2 array 3 in all "
               "5,537 pairs. No independent credit. Other arrays are from the same paper.",
               source=digest(ROOT/"hela_replicates.csv.gz"),lock=settings["prediction_sha256"],
               age="Open 150 minute bins, ages from integer frame numbers × recorded frame intervals. "
                   "Normalize to first mean per experiment. CV uses sample SD. "
                   "Average absolute errors over bins 2–10 then over experiments 1, 2 and 4."))
    for r in aggregate:
        print(r["model"],r["min_n"],round(r["mean_mape"],5),round(r["cv_mae"],5))


if __name__=="__main__":
    release()
