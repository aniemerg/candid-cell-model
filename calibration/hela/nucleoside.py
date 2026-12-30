"""Prospective numerical contrasts for existing HeLa nucleoside experiments.

Freeze *before* digitizing Hung Fig 4I or Burtnyak Fig S10. A known
direction of an intervention does not make its quantitative size known.
"""
from dataclasses import asdict, replace
import json
import math

import numpy as np
from scipy.optimize import brentq

from runs.hela.context import Context
from runs.hela.profile import PARAMETERS, load_profile
from runs.hela.queuine import K_NUCLEOSIDE_NM
from runs.hela.salvage import Exposure, Salvage, Vq_PMOL_H, VQ_PMOL_H, solve
from .measures import DATA, FROZEN, OUT, digest, read, write, write_json

DOSES = (0,1,2,2.5,5,10,15,20,25,40,50,75,100,125,150,200,250,500,1000)
Q_GELS = DATA/"transport/fig4_apb.csv"
FEATURES = ("fraction_His","fraction_Asn","fraction_Asp","fraction_Tyr",
            "medium_q_pmol","medium_Q_pmol","cytosol_q_pmol","cytosol_Q_pmol",
            "cytosol_Q5MP_pmol","q_uM","Q_uM","QMP_uM","bound_pmol","released_R5P_pmol",
            "ATP_to_ADP_pmol","released_guanine_pmol","retired_glycosides_pmol",
            "unrecovered_q_pmol","imported_Q_pmol","exported_Q_pmol","well_error_pmol",
            "min_physical")


def immediate(dose, hours, volume=2., per_well_h=VQ_PMOL_H):
    """Baseline. Constant whole-preparation capacity and instantaneous trapping.

    Integrate dM/dt=−V M/(M+Km·volume). This baseline has no cell-number
    conversion or enzyme inputs and makes every retained Q into QMP in KO.
    """
    total = dose*volume
    if not total:
        return 0.
    def time_error(remaining):
        return total-remaining+K_NUCLEOSIDE_NM*volume*math.log(total/remaining)-per_well_h*hours
    return total-brentq(time_error, total*1e-20, total)


def gel_target():
    record, = [r for r in read(Q_GELS) if r["genotype"]=="WT" and
               r["added_form"]=="Q" and r["competitor"]=="none" and int(r["added_nM"])==25]
    return float(record["reported_His_Q_fraction"])


def match_one_gel(k, key):
    """Each of three *different* processes can fit one fraction exactly.

    Change only Q entry, phosphorylation, or Q release. Do not read a
    single identified reaction constant out of a terminal tRNA fraction.
    """
    w = Exposure(nucleoside_nm=25.)
    y = gel_target()

    def candidate(log10_value):
        return replace(k, **{key:10.**log10_value})

    def residual(log10_value):
        return solve(w, [24.], candidate(log10_value), rtol=1e-8)[0]["fraction_His"]-y
    root = brentq(residual, -6., 4., xtol=2e-8)
    return candidate(root)


def scenarios(output=OUT):
    """Select the primary kinetic family using S9 q, without access to S10 Q."""
    available = json.loads((output/"availability/scenarios.json").read_text())
    # Keep the measured q saturation curve and use an explicit return flux
    # rather than a terminal disappearance without a chemical destination.
    central = Salvage(**available["export"])
    chosen = {"primary":central, "no_export":Salvage(),
              "slow_entry":Salvage(**available["uptake"]),
              "feedback":Salvage(**available["feedback"]),
              "unrecovered":Salvage(**available["unrecovered"]),
              "Q_returns_too":replace(central,Q_export_h=central.q_export_h),
              "gel_entry":match_one_gel(central,"Q_over_q"),
              "gel_kinase":match_one_gel(central,"phosphorylation_h"),
              "gel_release":match_one_gel(central,"Q_export_h"),
              "weak_direct":replace(central,direct_fraction=1.),
              "slow_kinase":replace(central,phosphorylation_h=.05),
              "fast_kinase":replace(central,phosphorylation_h=5.),
              "weak_QMP_binding":replace(central,qng1_k_uM=33.),
              "no_turnover":replace(central,trna_loss_h=0.),
              "no_phosphorylation":replace(central,phosphorylation_h=0.),
              "no_Q_entry":replace(central,Q_over_q=0.)}
    return chosen


def record(name, k, well, t, result):
    return dict(scenario=name, genotype=well.genotype, initial_cells=well.initial_cells,
                doubling_h=well.c.doubling_h, cytosol_pL=well.c.cytosol_pl,
                medium_mL=well.medium_ml, q_nm=well.base_nm, Q_nm=well.nucleoside_nm,
                time_h=t, cells=result["cells"], input_pmol=well.input_pmol,
                **{key:result[key] for key in FEATURES})


def burtnyak(scenarios, folder, doses=DOSES):
    rows = []
    for name,k in scenarios.items():
        for genotype in ("WT","SLC35F2_KO"):
            for dose in doses:
                w = Exposure(nucleoside_nm=dose,genotype=genotype)
                r, = solve(w, [48.], k, rtol=1.e-8)
                rows.append(record(name,k,w,48.,r))
    write(folder/"s10.csv",rows)


def freeze(folder=FROZEN/"nucleoside", output=OUT):
    options = scenarios(output)
    primary = options["primary"]
    # Predict WT, transporter loss and enzyme loss under both chemical forms.
    rows, gel = [], []
    for name,k in options.items():
        for genotype in ("WT","QNG1_KO","SLC35F2_KO","QTRT1_KO"):
            for q,Q in ((0.,250.),(250.,0.)):
                w = Exposure(q,Q,genotype)
                for t,r in zip((1.,4.,24.),solve(w,[1.,4.,24.],k,rtol=1e-9),strict=True):
                    rows.append(record(name,k,w,t,r))
        for q,Q in ((0.,25.),(25.,0.)):
            w=Exposure(q,Q)
            r,=solve(w,[24.],k,rtol=1.e-9)
            gel.append(record(name,k,w,24.,r))
    write(folder/"hung.csv",rows)
    write(folder/"gel_ambiguity.csv",gel)
    # Broad one-factor alternatives and explicitly crossed plating/kinase
    # uncertainty. These are scenarios, not a confidence distribution.
    uncertain = []
    base = Exposure(nucleoside_nm=250.,genotype="QNG1_KO")
    for count in (62500.,125000.,250000.,500000.,1.e6):
        for doubling in (18.5,22.7,24.67,36.,1000000.):
            w = replace(base, initial_cells=count,c=Context(doubling_h=doubling))
            for phos in (.01,.05,.2,1.,5.):
                k = replace(primary,phosphorylation_h=phos)
                r,=solve(w,[24.],k,rtol=2.e-8)
                uncertain.append(dict(phosphorylation_h=phos,**record("crossed",k,w,24.,r)))
    for field,values in (("cytosol_pl",(.6,1.4)),("size_scale",(.5,2.))):
        for val in values:
            w=replace(base,c=replace(Context(),**{field:val}))
            r,=solve(w,[24.],primary,rtol=1.e-8)
            uncertain.append(dict(phosphorylation_h=primary.phosphorylation_h,
                                  **record(f"{field}={val}",primary,w,24.,r)))
    write(folder/"sensitivity.csv",uncertain)
    burtnyak(options,folder)
    reference_cells = Vq_PMOL_H / (load_profile().pulse.uptake_u_h * Context().cytosol_pl) * 1.e6
    target, = [r for r in rows if r["scenario"]=="primary" and r["genotype"]=="QNG1_KO"
               and r["time_h"]==24. and r["Q_nm"]==250.]
    settings = dict(
        target="Hung et al. 2023 Fig 4I, QNG1-KO cytosolic Q5MP pmol, 24h, 250 nM external Q.",
        prior="The QNG1 direction is known. Numerical amount reserved. No plasma or clinical claim.",
        forecast_pmol=target["cytosol_Q5MP_pmol"], primary="primary",
        baseline="Fixed Fig 4A preparation capacity and instantaneous conversion of imported Q.",
        baseline_pmol=immediate(250.,24.), maximum_pmol=500.,
        metric="Absolute error pmol and log2 error for positive measurements. No pseudocounts.",
        transfer="The primary preserves full early uptake capacity and returns free q to medium. "
                 "The q-only return cannot determine a QNG1-KO QMP endpoint with Q input.",
        exposure="2 mL. Assumed 250k initial cells, 24.67 h doubling. No LC-MS rescaling.",
        compatible_early_assay_cells_if_kinetics_identical=reference_cells,
        uncertainty="Count and activity scenarios, not confidence limits. 1e6 h approximates no growth.",
        secondary="Burtnyak 2025 Fig S10, 48h Q series. Qualitative summary exposure. "
                  "Score all visible doses in grid, gel fractions separately from medium and extract pmol.",
        exclusions="Unplotted markers unknown, not zeros. Derived differences never scored twice.",
        calibration="Three variants separately constrained by WT 24 h His APB fraction at 25 nM Q. "
                    "Other settings depend on prior studies and q only.",
        options={name:asdict(k) for name,k in options.items()},
        source_sha256={p.name:digest(p) for p in (PARAMETERS,Q_GELS,
                        output/"availability/scenarios.json",DATA/"transport/fig4_kinetics.csv")},
        frozen_sha256={p.name:digest(p) for p in sorted(folder.glob("*.csv"))})
    write_json(folder/"settings.json",settings)
    print("Predicted pmol, primary and immediate:",settings["forecast_pmol"],settings["baseline_pmol"])


if __name__=="__main__":
    freeze()
