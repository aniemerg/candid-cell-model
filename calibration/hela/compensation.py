"""Predict oligomycin responses in HeLa glycolysis stress assays.

Acidification depends on the medium and the sensor. Without calibration,
test dimensionless ratios only. Report the net export and acid-equivalent
alternatives, with no conversion of instrument mpH into ATP flux.
"""

from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

from runs.hela import fuel,lower
from runs.hela.cell import Cell,CellConfig,Condition,s
from .adaptation_grid import options
from .measures import FROZEN,digest,write,write_json

LOCK=FROZEN/"compensation"
STUDIES=("mOGT","methoxy")


def protocols():
    base=fuel.responsive(CellConfig(well=s.Exposure(initial_cells=40000.,medium_ml=.5)))
    opts=options(base)
    for label in ("original","storage","lost_OCR","residual_only","both","coupled","smaller",
                  "larger","no_HK","no_GLUT","maintenance"):
        yield label,opts[label],2.,0.,1.,0.
    cfg=opts["coupled"]
    yield "pyruvate",cfg,2.,1.,1.,0.
    yield "no_glutamine",cfg,0.,0.,1.,0.
    yield "residual_10",cfg,2.,0.,1.,.1
    yield "short",cfg,2.,0.,.5,0.
    yield "long",cfg,2.,0.,1.5,0.
    yield "small_store",replace(cfg,metabolism=replace(cfg.metabolism,initial_glycogen_pg=2.92)),2.,0.,1.,0.


def schedule(study,scale):
    if study=="mOGT":
        return 60.,24.*scale,24.*scale,25.,25.
    # Glucose and dilution on sequential injections with nominal
    # starting volume 500 µL, no same-well wash or refeeding.
    return 25.,28.*scale,24.*scale,100*56/556,100*56/618


def project(study,tag,cfg,gln,pyruvate,interval,remaining):
    c=Cell(cfg)
    pre,t1,t2,glc1,glc2=schedule(study,interval)
    control=Condition(glucose_mM=0.,glutamine_mM=gln,pyruvate_mM=pyruvate)
    run=c.integrate([0.,pre/60.],control)
    first=run.continue_with((pre+t1*np.arange(1,4)/3.)/60.,replace(control,glucose_mM=glc1))
    last=first.continue_with((pre+t1+t2*np.arange(1,4)/3.)/60.,
                   replace(control,glucose_mM=glc2,activity=(("ATP5F1A",remaining),)))
    data=[]
    for phase,results in (("blank",run.rows()[-1:]),("basal",first.rows()),("inhibited",last.rows())):
        for j,r in enumerate(results,1):
            # All export estimates below are net rates per living model
            # cell in fmol/h. No 2-DG concentration response is assumed.
            lactate=r["lactate_out_fmol_h"]
            pyr=r["pyruvate_out_fmol_h"]
            co2=3.*r["oxidized_pyruvate_fmol_h"]+5.*r["glud_fmol_h"]+r["ast_glu_fmol_h"]
            nitrogen=r["gls_fmol_h"]+r["glud_fmol_h"]
            z=dict(study=study,scenario=tag,phase=phase,point=j,minute=60*r["time_h"],
                glucose_mM=r["glucose_mM"],glutamine_mM=gln,pyruvate_mM=pyruvate,
                remaining=remaining if phase=="inhibited" else 1.,protein_pg=r["protein_pg"],
                cells=r["cells"],lactate=lactate,pyruvate=pyr,co2=co2,ammonia=nitrogen,
                mct=lactate+pyr,carbon=lactate+pyr+co2,net=lactate+pyr+co2-nitrogen,
                oxygen=r["oxygen_fmol_h"],ATP_gly=r["net_glycolytic_atp_fmol_h"],
                ATP_ox=r["oxidative_atp_fmol_h"],ATP=r["cyt_atp_fmol"]+r["matrix_atp_fmol"],
                NADH_uM=r["nadh_uM"],min_fmol=r["min_metabolites_fmol"],
                carbon_error_pmol=r["carbon_error_pmol"],energy_error_fmol=r["energy_error_fmol"])
            data.append(z)
    metrics=[]
    for key in ("mct","lactate","carbon","net","ATP_gly"):
        for basis in ("cell","protein","well"):
            factor={"cell":lambda r:1.,"protein":lambda r:1./r["protein_pg"],"well":lambda r:r["cells"]}[basis]
            x=np.array([r[key]*factor(r) for r in data])
            for blank in (True,False):
                a=x-x[0] if blank else x
                base=a[1:4].max()
                cap=a[4:7].max()
                ratio=cap/base if base>0 else None
                metrics.append(dict(study=study,scenario=tag,observable=key,basis=basis,correct_blank=int(blank),
                    base=base,capacity=cap,reserve=cap-base,ratio=ratio,
                    primary=int(key=="mct" and blank and basis==("protein" if study=="mOGT" else "well"))))
    return data,metrics


def forecast(folder=LOCK):
    data,metrics=[],[]
    for tag,*args in protocols():
        for study in STUDIES:
            series,stats=project(study,tag,*args)
            data.extend(series)
            metrics.extend(stats)
            print(study,tag,next(r["ratio"] for r in stats if r["primary"]),flush=True)
    write(folder/"predictions.csv",data)
    write(folder/"metrics.csv",metrics)
    write_json(folder/"settings.json",dict(
       role="HeLa ECAR controls. Only assay metadata, titles and qualitative context known. "
       "Independent numerical test after development with hANT and Wang. "
       "No absolute conversion from ECAR to glycolytic ATP.",
       sources=["https://doi.org/10.1074/jbc.M116.726752","https://doi.org/10.1186/s12885-025-14133-9"],
       primary="coupled", baseline="original",null="ratio 1",
       measurement="Ratio of peak after oligomycin to peak after glucose, subtract final "
       "pre-glucose blank from each. mOGT compare Fig 5C/5B NT-siRNA. Methoxy Fig 7A "
       "DMSO curve. Use method-defined blank correction and skip 2-DG phase. "
       "Show uncertainty and timing sensitivity. Three readings at thirds of each interval.",
       media="Buffered 2 mM glutamine, no pyruvate, glucose-free 60 min then 25 mM glucose "
       "for 24 min for mOGT, 25 min then 10.07 mM for 28 min for Methoxy, then oligomycin "
       "for 24 min. Approximate sequential glucose dilution for the latter, hold other solutes. "
       "Glycogen initially fed. Full synthase block, residual oxygen as Hu Fig 5C.",
       mapping="MCT net lactate plus pyruvate H+ equivalents. Per protein for mOGT and well "
       "for Methoxy. Sensitivities include CO2 hydration or ammonia neutralization, per-cell "
       "basis, uncorrected levels and alternate media. No explicit buffering or nonmitochondrial OCR. "
       "Reserve differences and ratios share underlying measurements.",
       predictions_sha256=digest(folder/"predictions.csv"),metrics_sha256=digest(folder/"metrics.csv")))


if __name__=="__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv)>1 else LOCK)
