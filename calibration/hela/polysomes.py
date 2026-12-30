"""A restricted prediction of Tuorto Fig 4C using Fig 3 codon dwell.

At fixed, permissive ATP the model isolates how a change in transit
time redistributes a finite ribosome pool. SF and SF+q are separate
steady exposures, initialized from the same supplemented reference.
No empirical scaling of the gradient is fitted.
"""
from dataclasses import asdict,replace
import json
import math

import numpy as np
from scipy.integrate import solve_ivp

from runs.hela.expression import (
    Program, ExpressionConfig, N, NAMES, phenotype, polysomal_fraction, cohorts,
    relative_dwell, reference_ribosomes,
)
from .measures import DATA,FROZEN,OUT,write,write_json,read,digest

T = (0., 1/60., .5, 4., 24., 72., 360., 1080.)
SCENARIOS = {
    "fixed_start_rule":("sensitive",1.,1.,1.),
    "neutral":("neutral",1.,1.,1.),
    "old_HN":("historical",1.,1.,1.),
    "eight":("eight",1.,1.,1.),
    "SFq_codons":("empirical",1.,1.,1.),
    "initiation_75pct":("sensitive",.75,1.,1.),
    "initiation_50pct":("sensitive",.50,1.,1.),
    "available_mRNA_75pct":("sensitive",1.,.75,1.),
    "available_mRNA_50pct":("sensitive",1.,.5,1.),
    "more_ribosomes":("sensitive",1.,1.,1.2),
    "fewer_ribosomes":("sensitive",1.,1.,.9),
}


def cohort_flux(program):
    return [dict(name=g,**{k:v for k,v in asdict(cohorts()[g]).items()
                           if k not in ("name","codons")},
                 intrinsic_h=program.intrinsic[i],estimated_rna=program.templates[i],
                 rna_loss_h=program.rna_loss[i],chains_s=program.budget_h[i]/3600.,
                 count_loaded=program.occupied[i],slot_capacity=program.capacity[i],
                 reference_packing=program.occupied[i]/program.capacity[i],
                 speed_depleted=program.demand(program.initial[1],np.zeros(4))[0][i]
                                *program.config.speed_aa_s)
            for i,g in enumerate(NAMES)]


def project(program, fractions, initiation=1., activity=1., *, hours=T, method="BDF",rtol=1e-8):
    """Conditional transit/occupancy projection with the same live translation equations."""
    transcription=np.ones(N)
    def flux(x):
        phase=x[:-1].reshape(3,N)
        speed,request=program.demand(phase[1],fractions)
        return program.flux(phase,x[-1],speed,1.,transcription,initiation,active_scale=activity)

    def rhs(t,x):
        z=flux(x)
        return np.concatenate((z.template,z.engaged,z.protein,[z.mitochondrial]))
    x0=np.r_[program.initial.ravel(),1.]
    result=solve_ivp(rhs,(0.,max(hours)),x0,method=method,t_eval=hours,rtol=rtol,atol=rtol*1e-3)
    if not result.success:
        raise ArithmeticError(result.message)
    rows=[]
    for t,x in zip(result.t,result.y.T,strict=True):
        z=flux(x)
        state=x[:-1].reshape(3,N)
        cap=program.capacity*state[0]*activity
        ratio=program.occupied*state[1]/cap
        rows.append(dict(hour=t,
            polysome_fraction=polysomal_fraction(program,*state,activity),
            poisson_fraction=polysomal_fraction(program,*state,activity,law="poisson"),
            free=z.free, total=z.total, engaged=z.total-z.free, ribosome_residual=z.total-
            z.free-program.occupied@state[1], packed_fraction=z.packed,
            transient_overpacking=float(np.maximum(0.,ratio-1.).max()),
            residues_s=z.residues_s, ATP_equivalents_s=z.residues_s*4.,
            growth_h=z.growth, mass_pg=z.mass_pg, max_normalized_drift_h=float(np.abs(rhs(t,x)).max())))
    return rows


def predict(folder=FROZEN/"polysomes",output=OUT):
    rows,summary=[],[]
    ref=phenotype()[0]
    for label,(law,init,active,n) in SCENARIOS.items():
        program=Program(config=ExpressionConfig(decoding=law,ribosome_scale=n))
        depleted=project(program,np.zeros(4),init,active)
        full=project(program,ref)
        for group,exposure in (("SF",depleted),("SFq",full)):
            rows.extend(dict(scenario=label,group=group,**r) for r in exposure)
        a=depleted[-1]
        b=full[-1]
        summary.append(dict(scenario=label, SF=a["polysome_fraction"],SFq=b["polysome_fraction"],
                            SF_minus_SFq=a["polysome_fraction"]-b["polysome_fraction"],
                            SF_minus_SFq_poisson=a["poisson_fraction"]-b["poisson_fraction"],
                            SF_flux_ratio=a["residues_s"]/b["residues_s"],
                            SF_growth_ratio=a["growth_h"]/b["growth_h"],
                            SF_final_max_drift_h=a["max_normalized_drift_h"]))
    write(output/"expression/cohorts.csv",cohort_flux(Program()))
    write(folder/"profiles.csv",rows)
    write(folder/"forecast.csv",summary)
    write_json(folder/"settings.json",dict(
        target="Tuorto 2018 HeLa Fig 4C, polysomal AUC fraction. SF minus SF+q.",
        primary="fixed_start_rule", baseline="neutral",scenarios=SCENARIOS,
        inputs="Reference HeLa growth, 250 pg protein. Frozen Fig 3 HN speed response. "
               "Fixed initiation rule, saturating ATP. Calibrated to target replacement under SFq.",
        start="Supplemented reference. Hold either SFq-like modification or zero for 45 days. "
              "Long duration approximates steady exposure, not the physical imaging clock.",
        limits="SFq duration/dose borrowed from Fig 3. S and Sq have unknown q background. "
               "Initiation and accessible-template interventions are sensitivity only.",
        formula="Count tagged ribosomes with >=1 additional particle on that message. "
                "Equal total AUC per 80S equivalent, equal weights for free subunit pairs.",
        exposure="Figure 3 already informed the response. No Figure 4C numerical result used.",
        metric="Absolute error on signed SF minus SFq and separate errors on fractions.",
        particles=reference_ribosomes(),input_hashes={str(p.relative_to(DATA.parent)):digest(p) for p in (
             FROZEN/"dwell/settings.json", DATA/"codon_use/counts.csv.gz",
             DATA/"translation/hela_paired_mass_ribosomes.csv")},
        forecast_sha256=digest(folder/"forecast.csv")))
    print(summary[0])


if __name__=="__main__":
    predict()
