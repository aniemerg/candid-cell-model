"""POLR2A transfer and the distinct Ki67 runoff observation."""
import json

import numpy as np
from scipy.optimize import least_squares

from .elongation_revision import compare,fit,data,SOURCE,REVISED,POLR2A,KI67
from .elongation_axis import EXT
from .measures import OUT,read,write,write_json,native,digest


def runout():
    # Fig 3D aligns spontaneous switch-off traces by last visible spot.
    # The position of the last ribosome at this event is unknown, as is
    # the normalization relative to each polysome's own track median.
    rows=read(SOURCE/"pichon_fig3d.csv")
    x=np.array([float(r["time_before_last_detection_s_estimate"]) for r in rows])
    y=np.array([float(r["normalized_fluorescence_estimate"]) for r in rows])
    t,ix=np.unique(x,return_inverse=True)
    obs=np.bincount(ix,weights=y)/np.bincount(ix)
    length=KI67.tag_aa+KI67.tail_aa
    fits=[]
    frozen=json.loads((REVISED/"settings.json").read_text())["models"]
    fixed={"current":6.,**{r["model"]:r["speed_aa_s"] for r in frozen},"refit_runoff":None}
    for name,speed in fixed.items():
        def estimate(p):
            v=speed if speed is not None else p[2]
            delay=(1.-p[1])*length/v
            return p[0]*KI67.runoff(t+delay,v)
        x0,lo,hi=[1.3,.2],[.3,0.],[2.5,.8]
        if speed is None:
            x0.append(14.)
            lo.append(1.)
            hi.append(50.)
        r=least_squares(lambda p:estimate(p)-obs,x0,bounds=(lo,hi))
        if not r.success:
            raise ArithmeticError(r.message)
        fits.append(dict(scenario=name,speed_aa_s=speed if speed else r.x[2],
                    fitted_pre_signal=r.x[0],remaining_length_fraction=r.x[1],
                    **native(estimate(r.x),obs)))
    return fits


def release(output=OUT):
    if digest(SOURCE/"pichon_fig3f.csv")!=json.loads((REVISED/"settings.json").read_text())["source"]:
        raise ValueError("Development series changed")
    t,y=data(SOURCE/"pichon_fig5d.csv")
    rows,scores=compare(EXT,"POLR2A",t,y)
    _,short=compare(EXT,"POLR2A",t[t<=150.],y[t<=150.])
    scores=[dict(scope=scope,**r) for scope,values in (("original",short),("extended",scores)) for r in values]
    path=output/"elongation"
    write(path/"polr2a_matched.csv",rows)
    write(path/"polr2a_scores.csv",scores)
    write(path/"polr2a_postfit.csv",fit(POLR2A,t,y))
    write(path/"runoff_exploratory.csv",runout())
    write_json(path/"interpretation.json",dict(
        FRAP="Ki67 is an expressed reporter with mouse coding sequence. POLR2A is an "
             "endogenous tagged allele in another HeLa preparation. Scores compare "
             "prebleach-normalized serial means. Count coincident marker x-coordinates "
             "once, using their mean height. One early observation anchors the conditional forecast.",
        time_axis="150 s grid predeclared, then corrected to 300 s with identical equations. "
                 "The 86 resolvable peaks do not constitute 86 independent experiments.",
        runoff="Ki67 loss, 10 tracks. Fit the unknown remaining distance at last visible frame "
               "and the scale relative to each track median. No predictive credit. "
               "Refitted speed is an exploratory diagnostic only."))
    for r in scores:
        if r["model"] in ("current","capacity_bound","polysome_speed","optical_offset","limited_plateau"):
            print(r["scope"],r["model"],r["n"],round(r["mae"],4),round(r["anchored_mae"],4))


if __name__=="__main__":
    release()
