"""Polysome AUC and relative cumulative doublings per passage.

The gradient denominator is unknown in ribosome equivalents. Report
absolute levels, percentage-point changes and ratios independently.
No SD is assigned to the caps in Figure 4C. No per-hour growth is
extracted from Figure 4D (passage timings unavailable).
"""
import json
import math

import numpy as np
from scipy.optimize import brentq

from runs.hela.expression import Program, ExpressionConfig, BASE_GROWTH, polysomal_fraction
from .measures import DATA,FROZEN,OUT,read,write,write_json,digest
from .polysomes import project

LOCK=FROZEN/"polysomes"
SOURCE=DATA/"polysomes"


def measured():
    c={r["condition"]:float(r["mean_percent"])/100. for r in read(SOURCE/"figure4c.csv")}
    d=read(SOURCE/"figure4d.csv")
    points={key:{int(r["passage"]):float(r["population_doublings"]) for r in d
                 if r["condition"]==key and r["population_doublings"]} for key in ("SF","SF+q")}
    common=sorted(points["SF"].keys() & points["SF+q"].keys())
    slopes={k:float(np.polyfit(common,[v[t] for t in common],1)[0]) for k,v in points.items()}
    return dict(SF=c["SF"],SFq=c["SF+q"],delta=c["SF"]-c["SF+q"],ratio=c["SF"]/c["SF+q"],
                passages=common,slopes=slopes,slope_ratio=slopes["SF"]/slopes["SF+q"])


def score(r,m):
    s,q=float(r["SF"]),float(r["SFq"])
    growth=float(r["SF_growth_ratio"])
    return dict(model=r["scenario"],SF=s,SFq=q,SF_residual=s-m["SF"],SFq_residual=q-m["SFq"],
                difference=s-q,delta_error_pp=100.*(s-q-m["delta"]),
                abs_delta_error_pp=100.*abs(s-q-m["delta"]),
                ratio=s/q,ratio_error=s/q-m["ratio"],
                scale_from_SFq=m["SFq"]/q,SF_after_scaling=m["SFq"]*s/q,
                SF_scaled_error_pp=100.*(m["SFq"]*s/q-m["SF"]),
                predicted_growth_ratio=growth,
                growth_minus_passage_ratio=growth-m["slope_ratio"],
                implied_SF_to_SFq_passage_duration=m["slope_ratio"]/growth)


def capacity_bounds(p,observed):
    """An optimistic necessary condition for literal mapping of the gradient.

    Give at most one translating monosome to *each* available mRNA, even
    though some of those templates already carry polysomes. Keep the
    cytosolic replacement and growth budgets separate.
    """
    residues=p.length*p.chains
    slope=residues.sum()/3600.
    replacement=residues@p.intrinsic/3600.
    request=replacement+BASE_GROWTH*slope
    rows=[]
    for active in (1.,p.config.active_fraction):
        n_messages=p.templates.sum()*active
        for source,particles in [("median",p.particles)]+[
                (r["source_row"],float(r["rRNA_28S_copies_per_cell"])*250./float(r["protein_pg_per_cell"]))
                for r in read(DATA/"translation/hela_paired_mass_ribosomes.csv")]:
            max_busy=min(particles,particles*observed+n_messages)
            max_growth=(max_busy*p.config.speed_aa_s-replacement)/slope
            rows.append(dict(source_row=source,competent=particles,active_mRNA=n_messages,
                             assumed_polysome_fraction=observed,upper_engaged=max_busy,
                             requested_cytosolic_aa_s=request,required_replacement_aa_s=replacement,
                             required_growth_aa_s=BASE_GROWTH*slope,min_aa_s=request/max_busy,
                             lower_polysomes_at_6=max(0.,(request/6.-n_messages)/particles),
                             max_growth_h_at_6=max_growth,
                             min_doubling_h_at_6=math.log(2.)/max_growth if max_growth>0 else None))
    return rows


def reference_level(speed,scale):
    p=Program(config=ExpressionConfig(speed_aa_s=speed,ribosome_scale=scale))
    return polysomal_fraction(p,*p.initial)


def reconcile(m):
    """Post-release sensitivity only. Match the level, then fit the SF ratio.

    The first explanation changes only the AUC scale. Two others take AUC
    literally but change the basal speed or particle count. In each case
    infer one depletion-associated change in loading from the observed
    ratio. The growth effect is a diagnostic without using passage slopes.
    """
    p=Program()
    level=reference_level(6.,1.)
    speed=brentq(lambda v:reference_level(v,1.)-m["SFq"],6.,22.)
    scale=brentq(lambda f:reference_level(6.,f)-m["SFq"],1.,4.)
    fits=[]
    for name,v,n,offset in (("optical_scaling",6.,1.,m["SFq"]/level),
                             ("higher_speed",speed,1.,1.),("additional_particles",6.,scale,1.)):
        b=Program(config=ExpressionConfig(speed_aa_s=v,ribosome_scale=n))
        for driver in ("initiation","templates"):
            def simulate(a):
                return project(b,np.zeros(4),a if driver=="initiation" else 1.,
                               a if driver=="templates" else 1.,hours=(0.,1080.),rtol=2e-7)[-1]
            value=brentq(lambda a:offset*simulate(a)["polysome_fraction"]-m["SF"],.2,1.,xtol=1e-5)
            r=simulate(value)
            ratio=r["growth_h"]/BASE_GROWTH
            fits.append(dict(model=name,driver=driver,SFq_reference_aa_s=v,particles=b.particles,
                            AUC_factor=offset,fitted_multiplier=value,
                            fitted_SF=offset*r["polysome_fraction"],predicted_growth_ratio=ratio,
                            implied_SF_to_SFq_passage_duration=m["slope_ratio"]/ratio,
                            stationarity_h=r["max_normalized_drift_h"]))
    return fits


def release(output=OUT):
    cfg=json.loads((LOCK/"settings.json").read_text())
    if cfg["forecast_sha256"]!=digest(LOCK/"forecast.csv"):
        raise ValueError("Changed prediction")
    m=measured()
    rows=[score(r,m) for r in read(LOCK/"forecast.csv")]
    bounds=capacity_bounds(Program(),m["SFq"])
    folder=output/"polysomes"
    write(folder/"scores.csv",rows)
    write(folder/"capacity.csv",bounds)
    write_json(folder/"observed.json",m)
    print(m,rows[0],bounds[0],flush=True)
    fits=reconcile(m)
    write(folder/"reconciliation.csv",fits)
    for r in fits:
        print(r["model"],r["driver"],r["fitted_multiplier"],r["predicted_growth_ratio"])


if __name__=="__main__":
    release()
