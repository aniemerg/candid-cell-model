"""A cross-section of growing cells and the measurement made on it.

Sampling an asynchronous culture weights a cell age by the number of
births at that time and survival to the requested age. The same dry
mass and age series used by growth.py supplies an empirical birth cohort.
Growth laws and the observation scale are separable. A protein/volume
ratio is a separate assumption from the rate of division.
"""
from dataclasses import dataclass
import math

import numpy as np

from .growth import ANCHOR_H, euler_lotka
from .turnover import GROWTH_H_INV


def volume_pl(diameter_um):
    """Round, suspended sphere. 1000 µm³ per pL."""
    return (math.pi/6000.)*np.asarray(diameter_um)**3


def effective_density(nuclear_share=.22/1.16, nucleolar_share=.01,
                      compartment_mg_ml=(74.5,81.9,110.)):
    """mg/mL = pg/pL. Combine *disjoint* compartment volumes.

    Live HeLa NoRI means, https://doi.org/10.3389/fcell.2022.1017499.
    Geometry transferred from a different preparation, PMID 16418172
    (0.94 pL cytoplasm, 0.22 pL nucleus). Assign 1% of whole volume to
    nucleoli as a sensitivity parameter. Whole-cell cytoplasm includes
    organelle space. No matched per-cell volume or optical correction.
    """
    if not 0<=nucleolar_share<=nuclear_share<=1:
        raise ValueError("Nucleolar space must be contained in nuclear space")
    return np.dot((1.-nuclear_share,nuclear_share-nucleolar_share,nucleolar_share),
                  compartment_mg_ml)


def _integral(power,t):
    """∫ exp(power * age) d age from 0 to t, stable at zero power."""
    power,t=np.broadcast_arrays(power,t)
    return np.divide(np.expm1(power*t),power,out=t.astype(float,copy=True),where=power!=0.)


@dataclass(frozen=True)
class Population:
    """Exact mixture CDF under exponential growth up to a division event.

    Observed early mass (a.u. or pg) and cycle duration are paired by
    lineage. The overall size is rescaled once to the requested arithmetic
    population mean. No per-cell exposure data are used at forecast time.
    """
    birth: np.ndarray
    lifetime: np.ndarray
    growth: np.ndarray
    rate: float

    @classmethod
    def from_anchors(cls, mass_at_3h,division_h,mode="balanced"):
        mass=np.asarray(mass_at_3h,dtype=float)
        t=np.asarray(division_h,dtype=float)
        if (mass.shape!=t.shape or mass.ndim!=1 or not len(t) or np.any(mass<=0.)
            or np.any(t<=ANCHOR_H) or not np.isfinite(mass+t).all()):
            raise ValueError("Use one positive early size and later division age per cell")
        k=np.full_like(t,GROWTH_H_INV)
        if mode=="matched_duration":
            k=np.log(2.)/t
        elif mode=="timer":
            t=np.log(2.)/k
        elif mode=="no_birth_variation":
            mass=np.full_like(mass,mass.mean())
            t=np.log(2.)/k
        elif mode!="balanced":
            raise KeyError(mode)
        return cls(mass*np.exp(-k*ANCHOR_H),t,k,euler_lotka(t))

    @property
    def weight(self):
        return _integral(-self.rate,self.lifetime).sum()

    @property
    def mean(self):
        return np.dot(self.birth,_integral(self.growth-self.rate,self.lifetime))/self.weight

    def cdf(self,values,mean):
        """Stationary size CDF, assuming all births enter the cohort."""
        if not np.isfinite(mean) or mean<=0.:
            raise ValueError("The target mean must be positive")
        x=np.atleast_1d(values).astype(float)
        origin=self.birth*(mean/self.mean)
        age=np.log(np.maximum(1.,x[:,None]/origin))/self.growth
        mass=_integral(-self.rate,np.minimum(age,self.lifetime)).sum(axis=1)
        return mass/self.weight

    def probabilities(self,centers,mean,limits):
        """Category probabilities conditional on a detector's size window.

        Uniformly spaced samples are not required. Adopt midpoints between
        adjacent axis labels as the bin edges and use the exact gate limits.
        """
        x=np.asarray(centers,dtype=float)
        lo,hi=limits
        if x.ndim!=1 or len(x)<2 or not np.all(np.diff(x)>0) or not 0<=lo<hi:
            raise ValueError("An ordered axis and size window are required")
        edges=np.r_[lo,np.clip((x[1:]+x[:-1])*.5,lo,hi),hi]
        p=np.maximum(0.,np.diff(self.cdf(edges,mean)))
        if not p.sum()>0.:
            raise ValueError("No probability in detector window")
        return p/p.sum(),p.sum()
