"""Transfer an age-survival correction to other Ginzberg HeLa replicates.

The fluorescence proxy can have more dispersion than measured dry mass.
Represent extra variation as an independent multiplicative term with
mean one and constant squared CV. It captures any mismatch, whether
biological heterogeneity or measurement noise. No mechanism is assigned
to this nuisance term.
"""
import math
import json

import numpy as np

from .growth import tracks
from .size import relative_moments
from .size_release import LOCK,ROOT
from .measures import FROZEN, OUT, read, write, write_json, digest

PRED=FROZEN/"size_transfer"
FRAME_MIN=(15,16,15,15)


def forecasts(folder=PRED,output=OUT):
    source=read(output/"size/observed.csv")
    expected=[r for r in read(LOCK/"age.csv") if r["model"]=="balanced_survival"]
    shift=np.median([math.log1p(float(o["cv"])**2)-math.log1p(float(m["predicted_cv"])**2)
                     for o,m in zip(source,expected,strict=True)])
    dispersion=max(0.,math.expm1(shift))
    law=json.loads((LOCK/"settings.json").read_text())
    speed=law["reference"]["rate_h"]
    birth=law["birth_weight_h_inv"]
    cells=tracks("development")[0]+tracks("reserved")[0]
    m=np.array([c.anchor for c in cells])[:,None]
    t=np.array([c.division for c in cells])[:,None]
    results=[]
    for exp,mins in enumerate(FRAME_MIN,1):
        for mode in ("balanced","selection","extra_variation","same_study","linear"):
            levels=[]
            for i in range(10):
                frames=np.arange(1,101)
                f=frames[(frames*mins>150*i)&(frames*mins<150*(i+1))]
                h=f*mins/60.
                weights=np.exp(-birth*h)*np.ones_like(m)
                if mode in ("selection","extra_variation"):
                    weights=weights*(h<t)
                protein=m*np.exp(speed*(h-3.))
                if mode=="linear":
                    protein=m*(1.+h*speed/math.log(2.))/(1.+3.*speed/math.log(2.))
                moment=relative_moments(protein,weights)
                if mode=="same_study":
                    moment["mean"]=float(source[i]["relative_mean"])
                    moment["cv"]=float(source[i]["cv"])
                if mode=="extra_variation":
                    moment["cv"]=math.sqrt((1.+moment["cv"]**2)*(1.+dispersion)-1.)
                levels.append(moment)
            for i,record in enumerate(levels):
                results.append(dict(experiment=exp,frame_min=mins,model=mode,bin=i+1,
                                    relative_mean=record["mean"]/levels[0]["mean"],
                                    cv=record["cv"]))
    write(folder/"prediction.csv",results)
    write_json(folder/"settings.json",dict(
        revision="extra_variation",extra_cv=math.sqrt(dispersion),
        source="Ginzberg Fig 2 array 3. Liu dry-mass size and measured interdivision ages. "
               "Same balanced mass law. Remove cells whose observed interdivision interval has ended.",
        target="Figure 1 HeLa, four source arrays. Match 2.5-hour open bins between 0 and 25 h. "
               "Calibrate intensity to mean of first bin in each experiment. No stage information used.",
        metrics="Per experiment mean absolute relative error in relative mean and MAE of CV, bins 2–10. "
                "Also score bins with >=50 cells. Average experiments equally.",
        overlap="Exclude any experiment with evidence of shared observations with Figure 2 t=3. "
                "Report suspect cases separately. Same paper, not an independent laboratory.",
        baseline="Time-invariant growth ignoring selective retention, and earlier same-study age means.",
        prediction_sha256=digest(folder/"prediction.csv")))
    print("Additional multiplicative CV",math.sqrt(dispersion))


if __name__=="__main__":
    forecasts()
