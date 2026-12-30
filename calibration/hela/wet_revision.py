"""Two rival explanations of the broad HeLa Coulter histograms.

Extra log-normal variation covers volume per unit dry mass, growth,
suspension and readout variation together. An unresolved pair model
instead allows a single reported event to contain two independent cells.
Neither mechanism can be identified by the size histogram alone.
"""
import math

import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

from .measures import FROZEN,OUT,digest,write,write_json
from .wet_mass import AXIS,LIMITS,SOURCE,bins,population,summaries
from .wet_release import compare,observed

PRED=FROZEN/"wet_revision"
MODELS=("scale_only","extra_spread","paired_events","lognormal","empirical")


class Distributions:
    """Compute gated CDFs using a precomputed unit-mean singlet mixture."""

    def __init__(self,resolution=1200):
        pop=population()
        x=self.x=bins()
        lo,hi=LIMITS
        self.edges=np.r_[lo,np.clip(.5*(x[1:]+x[:-1]),lo,hi),hi]
        self.log_edges=np.log(self.edges)
        # Quantile quadrature avoids fit parameters per cell. Resolve the
        # lower and upper tails of the singlet distribution explicitly.
        edges=np.arange(4*resolution+1)/resolution
        q=np.maximum(0.,np.diff(pop.cdf(edges,1.)))
        q/=q.sum()
        self.center=(edges[1:]+edges[:-1])*.5
        self.mixture_cdf=np.r_[0.,q.cumsum()]
        self.support=edges
        self.pair_cdf=np.convolve(q,q).cumsum()
        self.pair_grid=(np.arange(len(self.pair_cdf))+1.5)/resolution
        # 320 mid-quantiles of the known biological shape for convolution
        # with a log-normal scale. Used only for nonzero extra variation.
        self.log_samples=np.log(np.interp((np.arange(320)+.5)/320,self.mixture_cdf,edges))

    def evaluate(self,name,mean,width=0.):
        if name=="scale_only":
            f=np.interp(self.edges/mean,self.support,self.mixture_cdf)
        elif name=="paired_events":
            m=self.edges/mean
            single=np.interp(m,self.support,self.mixture_cdf)
            pair=np.interp(m,self.pair_grid,self.pair_cdf)
            f=(1.-width)*single+width*pair
        elif name in ("extra_spread","lognormal"):
            # Multiplicative factor has expectation one before gating.
            x=(self.log_edges-math.log(mean)+.5*width**2)[:,None]
            if name=="extra_spread":
                x=x-self.log_samples
            f=ndtr(x/width).mean(axis=1)
        else:
            raise KeyError(name)
        p=np.maximum(0.,np.diff(f))
        return p/p.sum()

    def fit(self,name,sample):
        target=np.mean(sample,axis=0)
        if name=="empirical":
            return target,()
        guess=[3.12] if name=="scale_only" else [2.7,.2]
        def residual(theta):
            return (self.evaluate(name,*theta)-target).cumsum()[:-1]*np.sqrt(np.diff(self.x))
        bounds=([1.5],[5.]) if name=="scale_only" else ([1.5,.015],[5.,.65])
        result=least_squares(residual,guess,bounds=bounds,ftol=2e-10)
        if not result.success:
            raise ArithmeticError(result.message)
        return self.evaluate(name,*result.x),tuple(result.x)


def forecast(folder=PRED,output=OUT):
    d=Distributions()
    x=d.x
    y=np.array([p for _,p in observed("development")])
    predictions,summary,cv,parameters=[],[],[],{}
    for model in MODELS:
        p,theta=d.fit(model,y)
        parameters[model]=theta
        summary.append(dict(model=model,**summaries(x,p)))
        predictions.extend(dict(model=model,wet_mass_ng=a,probability=b)
                           for a,b in zip(x,p,strict=True))
        for i,row in enumerate(y):
            left,params=d.fit(model,np.delete(y,i,axis=0))
            cv.append(dict(model=model,repeat=i+1,**compare(x,left,row)))
    performance={name:np.mean([r["W1_ng"] for r in cv if r["model"]==name]) for name in MODELS}
    # Select a physiology-based model only. Compare to the more flexible
    # empirical and ordinary distribution controls on exactly the same rows.
    selected=min(("scale_only","extra_spread","paired_events"),key=performance.get)
    write(folder/"prediction.csv",predictions)
    write(folder/"moments.csv",summary)
    write(output/"wet_mass/omitted_repeats.csv",cv)
    write_json(folder/"settings.json",dict(
        target="Herzog et al. 2024, Fig 1c Coulter wet mass. Repeats 7 and 8. "
               "No response values used except previously available aggregate over all 8.",
        calibration="Fit equally weighted mean cumulative distribution in repeats 1–6 "
                    "by integrated squared residual. Evaluate leaving each repeat out.",
        primary=selected,omitted_W1_ng=performance,parameters=parameters,
        meanings="First parameter is the pre-gate singlet mean ng. Second is additional "
                 "multiplicative log SD for extra_spread or the pre-gate fraction of unresolved "
                 "pairs for paired_events. lognormal has a free total log SD. "
                 "Empirical averages the six normalized histograms.",
        comparison="Equal-repeat W1 distance (ng), KS, CV, quantiles and tails. No gating correction "
                   "to source heights. Include scales and mean-conditioned forecast from first lock.",
        axis_sha256=digest(AXIS),training_sha256=digest(SOURCE/"coulter_2024_repeats_1_6.csv.gz"),
        prediction_sha256=digest(folder/"prediction.csv")))
    print(selected,performance,parameters)


if __name__=="__main__":
    forecast()
