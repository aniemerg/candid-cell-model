"""Predict the age dependence of total protein in a fixed HeLa population.

Source of the *outcome* is Ginzberg et al. eLife 2018 Figure 2,
DATA_HeLa_Exp3.mat t=3. Only the stated sampling and binning enter here.
Since SE-A647 intensity is in arbitrary units, forecast relative to bin 1.
"""
from dataclasses import asdict
import math

import numpy as np

from runs.hela.expression import Program, phenotype, N
from runs.hela.growth import REFERENCE_PG, ANCHOR_H, euler_lotka
from .growth import tracks,fit
from .measures import FROZEN, DATA, write,write_json,digest


def relative_moments(values,weights):
    x=np.asarray(values).ravel()
    w=np.asarray(weights).ravel()
    ok=w>0
    x,w=x[ok],w[ok]
    if not len(x):
        raise ValueError("No eligible cells")
    w=w/w.sum()
    mean=float(w@x)
    std=float(np.sqrt(w@(x-mean)**2))
    order=np.argsort(x)
    middle=float(x[order][np.searchsorted(np.cumsum(w[order]),.5)])
    return dict(mean=mean,median=middle,cv=std/mean,log_sd=float(np.sqrt(w@(np.log(x)-w@np.log(x))**2)))


def balanced_reference():
    p=Program()
    speed,request=p.demand(p.initial[1],phenotype()[0])
    z=p.flux(p.initial,1.,speed,1.,np.ones(N),np.ones(N))
    return dict(rate_h=float(z.net_mass_h),mass_pg=float(z.mass_pg),
                synthesis_pg_h=float(z.produced_pg_h),loss_pg_h=float(z.degraded_pg_h),
                residues_s=float(z.residues_s),free_ribosomes=float(z.free),
                max_derivative_h=float(np.max(np.abs([z.template,z.protein,z.engaged]))))


def forecast(folder=FROZEN/"size"):
    reference=balanced_reference()
    r=reference["rate_h"]
    cells=tracks("development")[0]+tracks("reserved")[0]
    power=fit("allometric",cells)
    m3=np.array([c.anchor for c in cells])[:,None]
    duration=np.array([c.division for c in cells])[:,None]
    rate=euler_lotka(duration)
    _, predicted_end=power.events(m3)
    # A stationary, asynchronous population has more recently born cells.
    # Advance over all integer ages at 15-min resolution. Use the source
    # script's open boundaries, excluding exact multiples of ten frames.
    rows=[]
    for name in ("constant","linear","balanced","balanced_survival","dry_power",
                 "dry_power_survival","dry_power_size_clock"):
        records=[]
        for b in range(10):
            age=(10*b+np.arange(1,10))*.25
            survival=np.ones((len(cells),len(age)),dtype=bool)
            if name.endswith("survival"):
                survival=age<duration
            elif name.endswith("size_clock"):
                survival=age<predicted_end
            if name=="constant":
                mass=np.broadcast_to(m3,survival.shape)
            elif name=="linear":
                # One added birth mass per doubling time.
                mass=m3*(1.+age*r/math.log(2.))/(1.+ANCHOR_H*r/math.log(2.))
            elif name.startswith("balanced"):
                mass=m3*np.exp(r*(age-ANCHOR_H))
            else:
                # Extrapolate the interphase dry-mass law back from age 3
                # only to define a common early reference. No extrapolation
                # through negative ages or backward through division.
                z=1.-power.power
                clock=(age-ANCHOR_H)*power.k_g1
                if abs(z)<1.e-7:
                    mass=m3*np.exp(clock)
                else:
                    mass=REFERENCE_PG*((m3/REFERENCE_PG)**z+z*clock)**(1./z)
            weights=survival*np.exp(-rate*age)
            average_time=float((weights@age).sum()/weights.sum())
            records.append(dict(model=name,bin=b+1,first_frame=10*b+1,last_frame=10*b+9,
                                mean_age_h=average_time,retained=float(survival.mean()),
                                **relative_moments(mass,weights)))
        for rec in records:
            rows.append(dict(model=rec["model"],bin=rec["bin"],first_frame=rec["first_frame"],
                             last_frame=rec["last_frame"],mean_age_h=rec["mean_age_h"],
                             surviving_fraction=rec["retained"],
                             relative_mean=rec["mean"]/records[0]["mean"],
                             relative_median=rec["median"]/records[0]["median"],
                             predicted_cv=rec["cv"],predicted_log_sd=rec["log_sd"]))
    write(folder/"age.csv",rows)
    write_json(folder/"settings.json",dict(
        target="Ginzberg 2018 Fig 2, HeLa Exp3 t=3. SE-A647 protein-associated intensity vs age.",
        method="10 open-boundary bins of 10 frames, interval 15 min. Mean relative to bin 1.",
        primary="balanced",score="Mean absolute relative error across nonempty bins 2–10, equal weights.",
        secondary="Median by bin, CV (sample SD/mean), and mean comparison where n >= 50. "
                  "Dry mass dispersion transfers as a hypothesis, not a protein fraction assay.",
        alternatives="Linear doubling, dry-mass power law, selective retention using Liu cycle ages or predicted ages.",
        inputs="340 normal HeLa tracks across the now-developed Liu 30-min experiments. "
               "Assume protein is a constant dry-mass fraction and relative stain response is linear. "
               "Transfer the early size distribution and doubling program across preparations.",
        reference=reference,source_count=len(cells),birth_weight_h_inv=rate,dry_mass=asdict(power),
        exposure="No target numeric observations used. Sampling metadata and bin code inspected.",
        forecast_sha256=digest(folder/"age.csv")))
    print("Balanced HeLa per h",reference)
    print([(r["model"],round(r["relative_mean"],3)) for r in rows if r["bin"]==10])


if __name__=="__main__":
    forecast()
