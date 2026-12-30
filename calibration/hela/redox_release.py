"""Release the lifetime observations. Do not identify pH or an LDH rate from this fit."""
import json

import numpy as np
from scipy.optimize import least_squares

from runs.hela.redox import apparent_equilibrium, peredox_ps
from .measures import DATA, FROZEN, OUT, digest, native, read, write, write_json

LOCK=FROZEN/"redox"
ASSAY=DATA/"redox"


def normalize(v):
    return (v-v[0])/(v[-1]-v[0])


def adaptive(lp,values,mask,name):
    """Retrospective fits, equal dose weights. No fitted term is a pH measurement."""
    def response(log_gain,delta_ps=0.):
        gain=10.**log_gain*apparent_equilibrium()
        return np.array([peredox_ps(gain*r) for r in lp])+delta_ps
    if name=="gain":
        x0=[0.]
    elif name=="gain_ceiling":
        # An instrument span correction can also shift the apparent midpoint.
        def response(log_gain,ceiling):
            gain=10.**log_gain*apparent_equilibrium()
            return np.array([1527.+ceiling*(peredox_ps(gain*r)-1527.) for r in lp])
        x0=[0.,1.]
    elif name=="gain_pyruvate":
        # An endogenous substrate concentration equivalent (mM). A nuisance
        # parameter only. Distinct from the measured medium concentration.
        def response(log_gain,log_extra):
            l,p=10.*lp/(1.+lp),10./(1.+lp)
            r=10.**log_gain*apparent_equilibrium()*l/(p+10.**log_extra)
            return np.array([peredox_ps(v) for v in r])
        x0=[0.,-1.]
    else:
        raise KeyError(name)
    fit=least_squares(lambda x:(response(*x)-values)[mask],x0,bounds=(-4.,4.))
    if not fit.success:
        raise ArithmeticError(fit.message)
    return fit.x,response(*fit.x)


def release(output=OUT):
    cfg=json.loads((LOCK/"settings.json").read_text())
    if cfg["response_sha256"]!=digest(LOCK/"response.csv") or cfg["provenance"]!=digest(ASSAY/"held.md"):
        raise ValueError("Changed estimate or source specification")
    data=read(ASSAY/"chornyi_fig1a.csv")
    lp=np.array([float(r["lactate_pyruvate_ratio"]) for r in data])
    y=np.array([float(r["mean_lifetime_ps"]) for r in data])
    spread=np.array([float(r["sd_lifetime_ps"]) for r in data])
    forecasts=read(LOCK/"response.csv")
    curves,metrics=[],[]
    for name in dict.fromkeys(r["model"] for r in forecasts):
        values={float(r["ratio"]):float(r["lifetime_ps"]) for r in forecasts if r["model"]==name}
        pred=np.array([values[r] for r in lp])
        # Remove the calibrated endpoints when assessing the shape.
        shape=native(normalize(pred)[1:-1],normalize(y)[1:-1])
        offset=native(pred[1:]-pred[0],y[1:]-y[0])
        metrics.append(dict(model=name,**native(pred,y),shape_mae=shape["mae"],
                            shape_n=shape["n"],offset_mae_ps=offset["mae"],
                            offset_n=offset["n"],inside_one_sd=int((abs(pred-y)<=spread).sum())))
        for i,r in enumerate(data):
            curves.append(dict(model=name,**r,predicted_ps=pred[i],residual_ps=pred[i]-y[i],
                         normalized=normalize(y)[i],normalized_prediction=normalize(pred)[i]))
    fits,cv=[],[]
    for name in ("gain","gain_ceiling","gain_pyruvate"):
        x,full=adaptive(lp,y,np.ones(len(lp),dtype=bool),name)
        held=[]
        for i in range(len(lp)):
            vals,pred=adaptive(lp,y,np.arange(len(lp))!=i,name)
            held.append(pred[i])
            cv.append(dict(model=name,omitted_ratio=lp[i],observed_ps=y[i],predicted_ps=pred[i],
                           gain=10.**vals[0],residual_ps=pred[i]-y[i]))
        fits.append(dict(model=name,apparent_gain=10.**x[0],in_sample_mae=native(full,y)["mae"],
                         instrument_span=x[1] if name=="gain_ceiling" else None,
                         pyruvate_analog_mM=10.**x[1] if name=="gain_pyruvate" else None,
                         **native(held,y)))
    folder=output/"redox"
    write(folder/"matched.csv",curves)
    write(folder/"scores.csv",metrics)
    write(folder/"omitted.csv",cv)
    write(folder/"revision.csv",fits)
    write_json(folder/"interpretation.json",dict(
        context="Figure 1A. 10 min glucose-free medium, L+P=10 mM, 37 °C, cytosolic Peredox. "
                "SDs plotted over cells across 2–3 experiments. Unweighted comparison of eight dose means. "
                "Normalizing the endpoints spends those two values. The unscaled result is primary.",
        alternatives="Revision scores omit one dose in turn. A gain can arise from a pH offset, "
                     "transport partition, LDH disequilibrium or sensor affinity. A compressed upper "
                     "plateau could reflect instrument span or endogenous substrates. Neither is identified.",
        source=digest(ASSAY/"chornyi_fig1a.csv")))
    print(metrics[0],fits)


if __name__=="__main__":
    release()
