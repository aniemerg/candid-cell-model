"""Release the QNG1-KO well, separate two errors, then re-predict S10.

One well alone cannot identify cells times transporter abundance times
turnover. Fit that product and the QMP/Q partition in the KO, *without*
a QNG1 hydrolysis reaction. Keep several physical representations of
the product. WT is a diagnostic, not an additional constraint in the
primary revision. No Burtnyak S10 values enter these predictions.
"""
from dataclasses import asdict, replace
import json
import math

import numpy as np
from scipy.optimize import brentq

from runs.hela.context import Context
from runs.hela.queuine import K_NUCLEOSIDE_NM
from runs.hela.salvage import (
    Exposure, Salvage, QMP_TURNOVER_H_AT_33, reference, solve,
)
from .measures import FROZEN, OUT, DATA, read, write, write_json, digest
from .nucleoside import DOSES, record

HUNG = DATA/"hung/lcms.csv"
ORIGINAL = FROZEN/"nucleoside"
REVISED = FROZEN/"retention"


def numbers():
    return {(r["genotype"], r["compartment"]+"_"+r["form"]+"_pmol"):float(r["reported_pmol"])
            for r in read(HUNG)}


def compare(output=OUT):
    info = json.loads((ORIGINAL/"settings.json").read_text())
    for name, sha in info["frozen_sha256"].items():
        if digest(ORIGINAL/name)!=sha:
            raise ValueError("The source forecast changed")
    measurements=numbers()
    score, diagnostic = [], []
    for r in read(ORIGINAL/"hung.csv"):
        if float(r["time_h"])!=24. or float(r["Q_nm"])!=250.:
            continue
        for (g,key),v in measurements.items():
            if r["genotype"]!=g:
                continue
            pred=float(r[key])
            row=dict(scenario=r["scenario"],genotype=g,key=key,measured_pmol=v,
                     predicted_pmol=pred,abs_error_pmol=abs(pred-v),
                     log2_ratio=math.log2(pred/v) if pred>0 else None,
                     prediction_zero=int(pred==0))
            diagnostic.append(row)
            if g=="QNG1_KO" and key=="cytosol_Q5MP_pmol":
                score.append(row)
    target=measurements["QNG1_KO","cytosol_Q5MP_pmol"]
    null=info["baseline_pmol"]
    score.append(dict(scenario="instant_trapping_per_preparation",genotype="QNG1_KO",
                      key="cytosol_Q5MP_pmol", measured_pmol=target, predicted_pmol=null,
                      abs_error_pmol=abs(null-target),log2_ratio=math.log2(null/target),prediction_zero=0))
    write(output/"hung/forecast.csv",score)
    write(output/"hung/other_bars.csv",diagnostic)
    print(score[0])
    return info


def integrated_hours(growth, hours):
    return math.expm1(growth*hours)/growth if growth else hours


def imply_ko(k, desired, *, count=None, c=Context(), binding=100.):
    """Exact uptake integral, then solve for effective phosphorylation.

    No Q efflux, product feedback, q input, or initial Q in this KO.
    The nominal mass missing from the plot is *not* called uptake.
    The mobility of Q-5′MP is zero by assumption (Hung Fig 4I).
    """
    if k.Q_export_h or k.feedback_inv_uM or not 0 < desired["trapped"] < 500.:
        raise ValueError("Analytical inversion requires single-direction uptake")
    substrate = desired["trapped"]
    exposure = substrate+2.*K_NUCLEOSIDE_NM*math.log(500./(500.-substrate))
    tau = integrated_hours(c.growth,24.)
    maximum = reference().pulse.uptake_u_h*k.capacity_scale*k.Q_over_q*c.size_scale
    implied = exposure*1e6 / (tau*c.cytosol_pl*maximum)
    multiplier = 1. if count is None else implied/count
    w=Exposure(nucleoside_nm=250.,genotype="QNG1_KO",
               initial_cells=implied if count is None else count,c=c)
    initial=replace(k,Q_over_q=k.Q_over_q*multiplier,kinase_k_uM=binding)
    def residual(rate):
        p=replace(initial,phosphorylation_h=rate)
        r,=solve(w,[24.],p,rtol=8.e-10)
        return r["cytosol_Q5MP_pmol"]-desired["nucleotide"]
    rate=brentq(residual,0.,20.,xtol=1.e-10)
    return w,replace(initial,phosphorylation_h=rate)


def revise(folder=REVISED,output=OUT):
    info = compare(output)
    k0 = Salvage(**info["options"]["primary"])
    measurements = numbers()
    qm = measurements["QNG1_KO","medium_Q_pmol"]
    Q = measurements["QNG1_KO","cytosol_Q_pmol"]
    P = measurements["QNG1_KO","cytosol_Q5MP_pmol"]
    q_measured = sum(measurements["WT",loc+"_q_pmol"] for loc in ("medium","cytosol"))
    sources = {"cellular_only":(P+Q,P),
               "shared_recovery":(500.*(P+Q)/(P+Q+qm),500.*P/(P+Q+qm)),
               "medium_gap":(500.-qm,(500.-qm)*P/(P+Q))}
    setups = {}
    for name,(total,nucleotide) in sources.items():
        desired = dict(trapped=total,nucleotide=nucleotide)
        setups[name]=imply_ko(k0,desired)
        if name=="cellular_only":
            for count in (125000.,250000.,750000.,1000000.):
                setups[f"count_{int(count)}"]=imply_ko(k0,desired,count=count)
            for binding in (20.,500.):
                setups[f"phosphorylation_K_{int(binding)}"]=imply_ko(k0,desired,binding=binding)
            for doubling in (18.5,22.7,36.):
                setups[f"doubling_{doubling}"]=imply_ko(k0,desired,c=Context(doubling_h=doubling))
    diagnostic, conditions, frozen = [],[],[]
    for name,(ko,k) in setups.items():
        for g in ("WT","QNG1_KO"):
            w=replace(ko,genotype=g)
            result,=solve(w,[24.],k,rtol=5.e-10)
            diagnostic.append(record(name,k,w,24.,result))
        c=ko.c
        # Maximum WT enzymatic release at saturating QMP during 24 h,
        # no loss of enzyme activity. WT inputs transferred from KO only.
        enzyme_hours = c.pmol_per_well(c.amount("QNG1"),ko.initial_cells)*integrated_hours(c.growth,24.)
        ceiling = enzyme_hours*QMP_TURNOVER_H_AT_33*(1.+k.qng1_k_uM/33.)
        conditions.append(dict(
            scenario=name,initial_cells=ko.initial_cells,doubling_h=c.doubling_h,
            k_phosphorylation_h=k.phosphorylation_h,K_kinase_uM=k.kinase_k_uM,
            import_Q_uM_h=k.capacity_scale*reference().pulse.uptake_u_h*k.Q_over_q,
            KO_missing_from_500_pmol=500.-Q-P-qm,KO_medium_delta_pmol=result["medium_Q_pmol"]-qm,
            WT_cleavage_ceiling_pmol=ceiling,WT_free_q_observed_pmol=q_measured,
            minimum_WT_capacity_multiplier=q_measured/ceiling))
        for genotype in ("WT","SLC35F2_KO"):
            for dose in DOSES:
                w=replace(ko,nucleoside_nm=dose,genotype=genotype)
                r,=solve(w,[48.],k,rtol=1e-8)
                frozen.append(record(name,k,w,48.,r))
    write(output/"hung/revision.csv",conditions)
    write(output/"hung/revised_states.csv",diagnostic)
    write(folder/"s10.csv",frozen)
    write_json(folder/"settings.json",dict(
        source=digest(HUNG), earlier_forecast=digest(ORIGINAL/"s10.csv"), frozen=digest(folder/"s10.csv"),
        primary="cellular_only", scenario="Infer effective count from KO Q + QMP at fixed Vmax per cell. "
                "Infer phosphorylation from QMP at a fixed saturation scale. Use the same kinetic parameters "
                "and number of cells at exposure start for S10. Nominal 2 mL, no recovery correction.",
        compare="Original primary, shared recovery, attributing all medium loss, count/transport aliases.",
        withheld="Burtnyak et al. Fig S10. Qualitative direction known. No numerical series opened.",
        end_points="Mean absolute errors in pmol per compartment and form, gel fractions separately. "
                   "Positive-positive log2 errors with coverage. Unplotted analytes are unknown.",
        options={name:dict(initial_cells=w.initial_cells,doubling_h=w.c.doubling_h,
                           kinetics=asdict(k)) for name,(w,k) in setups.items()}))
    print(conditions[0])


if __name__=="__main__":
    revise()
