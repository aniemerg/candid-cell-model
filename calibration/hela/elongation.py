"""Forecast two HeLa SunTag recoveries before releasing the traces."""
from dataclasses import replace

import numpy as np

from runs.hela.elongation import KI67, POLR2A
from runs.hela.expression import ExpressionConfig
from .measures import FROZEN,OUT,digest,read,write,write_json

LOCK=FROZEN/"elongation"
REPS={"Ki67":(KI67,400),"POLR2A":(POLR2A,150)}


def forecast(folder=LOCK,output=OUT):
    lower=float(read(output/"polysomes/capacity.csv")[0]["min_aa_s"])
    fast=next(float(r["SFq_reference_aa_s"])
              for r in read(output/"polysomes/reconciliation.csv") if r["model"]=="higher_speed")
    speed=ExpressionConfig().speed_aa_s
    cases={"current":(speed,4123./3.,0.,0.),
           "capacity_bound":(lower,4123./3.,0.,0.),
           "polysome_speed":(fast,4123./3.,0.,0.),
           "slow":(4.,4123./3.,0.,0.),
           "cassette":(speed,1419.,0.,0.),
           "tunnel":(speed,1419.,35.,0.),
           "residual_bleach":(speed,4123./3.,0.,.1)}
    rows=[]
    for label,(construct,last) in REPS.items():
        t=np.arange(0.,last+1.,2.)
        for name,(rate,tag,tunnel,residual) in cases.items():
            reporter=replace(construct,tag_aa=tag,emergence_aa=tunnel)
            y=reporter.recovery(t,rate,residual)
            rows.extend(dict(construct=label,model=name,time_s=x,prebleach_fraction=z)
                        for x,z in zip(t,y,strict=True))
    write(folder/"prediction.csv",rows)
    write_json(folder/"settings.json",dict(source="https://doi.org/10.1083/jcb.201605024",
        targets="Fig 3F HeLa SunTag ×56 – Hygro – mouse Ki67, then Fig 5D endogenous "
                "POLR2A with N-terminal SunTag. Exclude first 15 s per methods. "
                "Plotted response divided by prebleach. Mean curve only. No raw intensities.",
        geometry="Ki67 tail 3518 aa, POLR2A 1970 aa after the tag. Nominal tag "
                 "4123/3 aa vs spliced supplementary geometry 1419 aa. First-order tag ramp. "
                 "Constant speed, immediate binding and release, steady initiation.",
        primary="current",cases=cases,
        comparison="MAE, RMSE and bias over digitizable times >=15 s per reporter on a common grid. "
                   "Compare slope with free intercept. Also use first eligible observation as a "
                   "nuisance anchor for remaining dark fraction and exclude that observation.",
        exposure="Agent saw review estimates, reporter metadata and verbal results. Numerical "
                 "recoveries not digitized. Assess transfer of speed after fitting Ki67 on POLR2A. "
                 "Same laboratory. Reporter rates may differ from proteome-wide average.",
        prediction_sha256=digest(folder/"prediction.csv")))


if __name__=="__main__":
    forecast()
