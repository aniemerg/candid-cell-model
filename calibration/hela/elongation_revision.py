"""Estimate recovery and effective velocity in the Ki67 reporter only.

An initial offset can include unbleached signal and rapidly recovered
background. A sub-unit plateau can reflect a slow component. An alternative
exponential exchange model includes independent label replacement. Mean
curves alone do not identify all three. Report fits as diagnostics.
"""
import json
import math

import numpy as np
from scipy.optimize import least_squares

from .elongation import LOCK,KI67,POLR2A
from .measures import DATA, FROZEN, OUT, read, write, write_json, native, digest

REVISED=FROZEN/"elongation_revision"
SOURCE=DATA/"elongation"


def data(path):
    rows=read(path)
    t=np.array([float(r["time_after_bleach_s_estimate"]) for r in rows])
    y=np.array([float(r["normalized_fluorescence_estimate"]) for r in rows])
    if np.any(np.diff(t)<0) or not np.isfinite(t+y).all():
        raise ValueError("Expected one observed mean per time")
    # Two markers may share a pixel-column. Average at that estimated
    # time rather than pretending to know their order (Ki67, 72.6 s).
    time,inverse=np.unique(t,return_inverse=True)
    values=np.bincount(inverse,weights=y)/np.bincount(inverse)
    return time[time>=15.],values[time>=15.]


def compare(lock,label,t,y):
    cfg=json.loads((lock/"settings.json").read_text())
    if digest(lock/"prediction.csv")!=cfg["prediction_sha256"]:
        raise ValueError("Changed recovery curve")
    source=[r for r in read(lock/"prediction.csv") if r["construct"]==label]
    rows,scores=[],[]
    for name in dict.fromkeys(r["model"] for r in source):
        series=[r for r in source if r["model"]==name]
        x=np.array([float(r["time_s"]) for r in series])
        val=np.array([float(r["prebleach_fraction"]) for r in series])
        if x[0]>t[0] or x[-1]<t[-1]:
            raise ValueError("Prediction grid misses observed time")
        q=np.interp(t,x,val)
        corrected=1.-(1.-q)*(1.-y[0])/(1.-q[0])
        s=native(corrected[1:],y[1:])
        slopes=lambda v:np.polyfit(t,v,1)[0]
        scores.append(dict(construct=label,model=name,**native(q,y),
                          slope_s=slopes(q),observed_slope_s=slopes(y),first_time_s=t[0],
                          anchored_slope_s=slopes(corrected),anchored_n=s["n"],
                          anchored_mae=s["mae"],anchored_rmse=s["rmse"]))
        for a,b,c,d in zip(t,y,q,corrected,strict=True):
            rows.append(dict(construct=label,model=name,time_s=a,observed=b,predicted=c,
                             predicted_anchored=d,anchor=int(a==t[0])))
    return rows,scores


def response(reporter,t,speed,residual,plateau=1.,exchange_seconds=math.inf):
    # Reported scFv half-time 5–10 min, cited by Pichon et al. Conditional
    # sensitivity only. Complete replacement is assumed on dissociation.
    signal=reporter.remaining(t,speed)*np.exp(-np.log(2.)*t/exchange_seconds)
    return plateau-(plateau-residual)*signal


def fit(reporter,t,y,end=None):
    keep=t<=(end or t[-1])
    for mode,exchange,plateau in (("optical_offset",math.inf,False),
                                 ("limited_plateau",math.inf,True),
                                 ("exchange_300s",300.,False),
                                 ("exchange_600s",600.,False)):
        def calc(x):
            return response(reporter,t,*x,exchange_seconds=exchange)
        x0=[10.,.25]+([.95] if plateau else [])
        lo=[1.,0.]+([.6] if plateau else [])
        hi=[40.,.99]+([1.3] if plateau else [])
        result=least_squares(lambda x:(calc(x)-y)[keep],x0,bounds=(lo,hi))
        if not result.success:
            raise RuntimeError(result.message)
        yield dict(model=mode,speed_aa_s=result.x[0],residual=result.x[1],
                   plateau=result.x[2] if plateau else 1.,
                   exchange_half_s=exchange if np.isfinite(exchange) else None,
                   last_fit_second=t[keep][-1],**native(calc(result.x),y))


def from_fit(reporter,t,f):
    return response(reporter,t,f["speed_aa_s"],f["residual"],f["plateau"],
                    f["exchange_half_s"] or math.inf)


def revision(folder=REVISED,output=OUT):
    t,y=data(SOURCE/"pichon_fig3f.csv")
    results,scores=compare(LOCK,"Ki67",t,y)
    fits=list(fit(KI67,t,y))
    path=output/"elongation"
    write(path/"ki67_matched.csv",results)
    write(path/"ki67_scores.csv",scores)
    write(path/"ki67_fits.csv",fits+list(fit(KI67,t,y,150.))+list(fit(KI67,t,y,220.)))
    grid=np.arange(0.,151.,2.)
    forecasts=[]
    for f in fits:
        name=f["model"]
        pred=from_fit(POLR2A,grid,f)
        forecasts.extend(dict(construct="POLR2A",model=name,time_s=a,prebleach_fraction=b)
                        for a,b in zip(grid,pred,strict=True))
    write(folder/"prediction.csv",forecasts)
    write_json(folder/"settings.json",dict(
        target="Pichon et al. 2016, Fig 5D endogenous HeLa POLR2A. Measurement same as Fig 3F.",
        primary="optical_offset",models=fits,
        metrics="Compare full prediction and dark fraction anchored to first eligible point "
                "against other speeds. MAE at >=15s, exclude anchor when used. Equal samples. "
                "Plotted means, heavily correlated. No independent-cell standard errors.",
        explanation="Hold unit plateau and v constant in primary. Fit nonzero y-intercept to "
                    "Ki67 15.4–372.5 s. Alternatives allow an empirical plateau or exchange. "
                    "Do not transfer the reporter speed to bulk translation as a measurement.",
        exposure="Ki67 reporter rate of 18 aa/s reported by authors seen after Fig 3F lock. "
                 "Fig 5D numerical recovery not used. No certainty of blind qualitative transfer.",
        source=digest(SOURCE/"pichon_fig3f.csv"),prediction_sha256=digest(folder/"prediction.csv")))
    print("Ki67",len(t),"mean points")
    for s in scores:
        print(s["model"],round(s["mae"],4),round(s["anchored_mae"],4))
    for f in fits:
        print(f["model"],f["speed_aa_s"],f["residual"],f["plateau"],f["mae"])


if __name__=="__main__":
    revision()
