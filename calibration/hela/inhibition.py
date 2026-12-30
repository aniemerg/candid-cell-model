"""HeLa lactate accumulation in Niu Fig 2b. Retrospective exposure caveats.

A phenotypic half-response is not an enzyme IC50. Infer a single access
factor that would give 50% of *extracellular lactate* under a different
short-duration assay. Freeze this response and a broad activity range
before the new bar heights are extracted. The inferred exposure measures
nothing about absolute drug concentrations in the cell.
"""
from dataclasses import replace
import math

from scipy.optimize import brentq

from runs.hela.cell import Cell,CellConfig,Condition,s
from .measures import DATA,FROZEN,read,write,write_json,digest

LOCK=FROZEN/"inhibition"
# Billiard et al., PMC4178217 Fig 1A recombinant enzyme concentrations
# producing 50% inhibition, µM. Treat the ratio as a relative sensitivity
# only. Inhibitors affect activity of sites, not the number of chains.
IA,IB=.0026,.043


def relative_sites(dose,exposure):
    return 1./(1.+dose*exposure/IA),1./(1.+dose*exposure/IB)


def challenge(condition,cell,h,a,b):
    u=replace(condition,activity=(("LDHA",a),("LDHB",b)))
    return cell.integrate([h],u,rtol=1.e-6).rows()[-1]


def calibrate():
    # Billiard et al. Fig 1C graph ~2 µM on lactate (viability
    # normalized). Model an hour in high glucose in a buffered assay.
    cell=Cell(CellConfig(well=s.Exposure()))
    cond=Condition(glucose_mM=25.)
    control=challenge(cond,cell,1.,1.,1.)
    def response(log):
        r=challenge(cond,cell,1.,*relative_sites(2.,10.**log))
        return r["lactate_out_pmol"]/r["cells"]*control["cells"]/control["lactate_out_pmol"]-.5
    # Exposure is an effective horizontal displacement, not free drug.
    return 10.**brentq(response,-5.,1.,xtol=5.e-4)


def forecast(folder=LOCK):
    activity=read(DATA/"inhibition/activity_context.csv")
    extrapolated=sum(float(r["mean_relative_to_vehicle"]) for r in activity[1:])/2.
    scale=calibrate()
    entries={
        "vehicle":(1.,1.), "oxamate":(extrapolated,extrapolated),
        "GSK":relative_sites(75.,scale),"unit_access":relative_sites(75.,1.),
        "GSK_low":relative_sites(75.,scale*.1),"GSK_high":relative_sites(75.,scale*10.),
        "no_LDHA":(0.,1.),"no_LDHB":(1.,0.),
    }
    for level in (0.,.002,.005,.01,.02,.03,.05,.10,.20,.40,.60,.80):
        entries[f"residual_{level:g}"]=(level,level)
    results=[]
    for case,vol,batch,seed in (("nominal",1.,True,700_000.),
                               ("smaller",.5,True,700_000.),
                               ("larger",2.,True,700_000.),
                               ("clamped",1.,False,700_000.),
                               ("overnight",1.,True,1_050_000.)):
        well=s.Exposure(initial_cells=seed,medium_ml=vol)
        cell=Cell(CellConfig(well=well,finite_glucose=batch,finite_organic_acids=batch))
        cond=Condition(glucose_mM=1000./180.156)
        for label,(a,b) in entries.items():
            if label not in ("vehicle","oxamate","GSK") and case!="nominal":
                continue
            r=challenge(cond,cell,6.,a,b)
            if label=="vehicle":
                ref=r
            ratio=r["lactate_out_pmol"]/ref["lactate_out_pmol"]
            results.append(dict(scenario=case,intervention=label,residual_A=a,residual_B=b,
                        initial_cells=seed,mL=vol,finite=batch,exposure_h=6.,
                        accumulated_lactate_pmol=r["lactate_out_pmol"],
                        relative_lactate=ratio,relative_per_final_cell=ratio*ref["cells"]/r["cells"],
                        relative_cells=r["cells"]/ref["cells"],glucose_mM=r["glucose_mM"],
                        cyt_nadh_uM=r["nadh_uM"],energy_charge=r["energy_charge"],
                        carbon_error_pmol=r["carbon_error_pmol"],nadh_error_fmol=r["nadh_error_fmol"]))
            print(case,label,round(ratio,5),flush=True)
    write(folder/"prediction.csv",results)
    write_json(folder/"settings.json",dict(
        source="https://doi.org/10.1186/s40170-018-0192-5, Fig 2b, HeLa 6 h lactate "
               "accumulation after medium exchange, 1 g/L D-glucose. Serum-free.",
        primary="nominal",conditions=["oxamate","GSK"],GSK_effective_scale=scale,
        GSK="Short separate HeLa lactate EC50 graph (~2 µM), recombinant IC50 ratio. "
            "Assume 1 h, 25 mM glucose for conditioning. Transfer to another duration/medium.",
        oxamate="Interpolation of lysate activities after 24 h at 40 and 60 mM. "
                "A weak scenario. Does not establish acute intracellular catalytic occupancy.",
        caveats="Nominal 1 mL at 700000 cells is an assumption. No target-specific concentration, "
                "toxicity, dose-dependent competition, off-target or osmotic effects included.",
        metric="Post-vehicle normalized extracellular lactate MAE on two bars. Also response "
               "difference, unity and common 50% phenotypic controls, activity equivalence curve.",
        exposure="Caption disclosed similar lactate output. Numeric means unextracted. "
                 "Figure 4 tracer fractions reserved separately. Do not infer TCA labeling from net flux.",
        source_sha256=digest(DATA/"inhibition/activity_context.csv"),
        prediction_sha256=digest(folder/"prediction.csv")))


if __name__=="__main__":
    forecast()
