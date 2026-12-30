"""Conditional 24 h metabolic history and an acute lactate challenge.

Marín-Hernández et al., FEBS J 2014, doi:10.1111/febs.12864.
Fixed before matching the full HeLa Table 4. Source prose already exposed
an approximate 2.5-fold rise in glycolytic flux after severe limitation
and a large glycogen drop (~80%). Treat this as retrospective, including
the absolute values. Do not fit the challenge table.
"""

from dataclasses import replace
from pathlib import Path
import sys

from scipy.optimize import brentq

from runs.hela.cell import Cell, Condition, CellConfig, s
from runs.hela import adaptation, lower, fuel
from runs.hela.crowding import Limit
from runs.hela.glucose_transport import CASES, Carrier
from .measures import FROZEN, write, write_json, digest

LOCK = FROZEN / "conditioning"
HISTORIES = (25.0, 5.0, 2.5)
TAGS = ("utilization", "matched", "measured", "conditioned")
PARAMETERS = {
    25.0: CASES["measured"],
    5.0: CASES["normal"],
    2.5: Carrier(outside_mM=2.0, capacity=18.0),
}
DURATION = 10 / 60


def culture(tag, n, g, rtol):
    # Equivalent to 1 mL. The 5e6 in 15 mL in the paper is before
    # expansion to 90% confluency. Anchor the number drawing down glucose
    # at the later stage instead of equating that inoculum with harvest.
    cfg = fuel.responsive(
        CellConfig(
            well=s.Exposure(initial_cells=n, medium_ml=1.0),
            finite_glucose=True,
            finite_organic_acids=True,
        )
    )
    carrier = CASES["measured"] if tag == "conditioned" else CASES.get(tag)
    cfg = replace(
        lower.storage_response(cfg, effectors=True),
        adaptation=adaptation.Parameters(),
        glucose_carrier=carrier,
        growth_limit=Limit(basal_fraction=0.0),
    )
    return Cell(cfg).integrate(
        [0.0, 3.0, 6.0, 9.0, 12.0], Condition(glucose_mM=g, glutamine_mM=2.0), rtol=rtol
    )


def fit_density(tag, rtol=2e-7):
    # A single nuisance parameter per kinetic law. Reuse it without
    # changes for all other glucose concentrations and both 12 h windows.
    def objective(count):
        tr = culture(tag, count, 25.0, rtol)
        return tr.rows()[-1]["glucose_mM"] - 15.0

    return brentq(objective, 1e5, 1e7, rtol=1e-5)


def assay(tag, g, n, *, rtol=2e-7, loading=4.5):
    first = culture(tag, n, g, rtol)
    last = first.continue_with([15.0, 18.0, 21.0, 24.0], renew_carbon=True, rtol=rtol)
    r = last.rows()[-1]
    # Express the assayed suspension at 4.5 mg/mL (reported 3–6).
    # Scale the new volume to the retained population. No fresh population
    # or intracellular reinitialization. q and Q are absent throughout.
    cfg = last.cell.config
    volume = r["cells"] * r["protein_pg"] * 1.0e-9 / loading
    cfg = replace(cfg, well=replace(cfg.well, medium_ml=volume))
    if tag == "conditioned":
        # Table 1 activity transferred only at assay. This is an input,
        # not a prediction of a change in isoform expression.
        cfg = replace(cfg, glucose_carrier=PARAMETERS[g])
    sample = replace(last, cell=Cell(cfg))
    u = Condition(glucose_mM=0.0, glutamine_mM=0.0)
    pre = sample.continue_with([24.0 + DURATION], u, renew_carbon=True, rtol=rtol)
    initial = pre.rows()[-1]
    start = float(pre.times[-1])
    rows = []

    def add(kind, bath, prediction):
        rows.append(
            dict(
                scenario=tag,
                initial_mM=g,
                endpoint=kind,
                assay_mM=bath,
                predicted=prediction,
                conditioning_cells_mL=n,
                loading_mg_mL=loading,
            )
        )

    add("residual", None, first.rows()[-1]["glucose_mM"])
    add("glycogen", None, 1e3 * r["glycogen_fmol"] / r["protein_pg"])
    records = []

    def collect(tr, interval, added=None):
        for x in tr.rows():
            records.append(
                dict(
                    scenario=tag,
                    initial_mM=g,
                    interval=interval,
                    bath_added_mM=added,
                    time_h=x["time_h"],
                    cells=x["cells"],
                    protein_pg=x["protein_pg"],
                    glucose_mM=x["glucose_mM"],
                    glutamine_mM=x["glutamine_mM"],
                    cyt_glucose_fmol=x["free_glucose_fmol"],
                    glycogen_fmol=x["glycogen_fmol"],
                    uptake_fmol_h=x["glucose_in_fmol_h"],
                    lactate_out_fmol_h=x["lactate_out_fmol_h"],
                    lactate_fmol=x["lactate_fmol"],
                    LDH_cumulative_fmol=x["ldh_net_fmol"],
                    carbon_error_pmol=x["carbon_error_pmol"],
                    energy_error_fmol=x["energy_error_fmol"],
                    min_energy_fmol=x["min_energy_fmol"],
                    min_metabolites_fmol=x["min_metabolites_fmol"],
                )
            )

    collect(first, "conditioning 1")
    collect(last, "conditioning 2")
    collect(pre, "preincubation")
    for added in (0.0, 5.0):
        pulse = pre.continue_with(
            [start + DURATION / 2, start + DURATION], replace(u, glucose_mM=added), rtol=rtol
        )
        collect(pulse, "assay", added)
        final = pulse.rows()[-1]
        # 0, 5 and 10 min linear slope = endpoint difference / 10.
        # Whole suspension extracted. Count newly formed lactate, not
        # export of pre-existing intracellular lactate. Rounding aside,
        # the change in extracellular + intracellular lactate should agree.
        mg_norm = 1.0e3 / initial["protein_pg"]
        rate = (final["ldh_net_fmol"] - initial["ldh_net_fmol"]) * mg_norm / 10.0
        add("lactate", added, rate)
        # Use actual initial protein concentration and cell count to
        # distinguish medium export from net lactate production.
        pmol = final["lactate_out_pmol"] - initial["lactate_out_pmol"]
        export = 1e3 * pmol / initial["cells"]
        growth = final["cells"] / initial["cells"]
        total = export + final["lactate_fmol"] * growth - initial["lactate_fmol"]
        add("export", added, export * mg_norm / 10.0)
        add("total", added, total * mg_norm / 10.0)
    return rows, records


def forecast(dest=LOCK):
    data, points, params = [], [], []
    density = {}
    for tag in TAGS:
        law = "measured" if tag == "conditioned" else tag
        if law not in density:
            density[law] = fit_density(law)
        n = density[law]
        params.append(dict(scenario=tag, conditioning_cells_mL=n))
        for g in HISTORIES:
            p, z = assay(tag, g, n)
            print(tag, g, round(n), *(round(r["predicted"], 4) for r in p), flush=True)
            points += p
            data += z
    write(dest / "profiles.csv", data)
    write(dest / "predictions.csv", points)
    write(dest / "density.csv", params)
    write_json(
        dest / "context.json",
        dict(
            source="https://doi.org/10.1111/febs.12864",
            prior="Methods, carrier activity in Table 1, glucose residual after 12 h, qualitative trend and approximate magnitudes (2.5-fold flux, ~80% glycogen drop) already known. "
            "Correction to the original context at 07433e369: data/fuel already included the Table 4 glycogen and no-glucose flux values, and earlier sensitivity scenarios used the small store. Use all outcomes as retrospective development.",
            question="Can a concentration-dependent carrier explain metabolic memory after transfer to a common assay bath?",
            primary="matched",
            reference="utilization",
            sensitivity=["measured", "conditioned"],
            preparation="90% confluent HeLa. Low request for new cell material, unchanged protein replacement. "
            "Retain live cells without imposing staining-dependent loss. 24 h at 25, 5 or 2.5 mM initial glucose with 12 h medium renewal. "
            "2 mM Gln assumed. Effective cell concentration inferred from 15 mM remaining of 25 mM at 12 h. "
            "After transfer to buffer use 4.5 mg cellular protein/mL (3–6 reported), no external glutamine. "
            "10 min preincubation then 5 mM or no added glucose, readings after 5 and 10 min.",
            endpoint="Absolute errors in HeLa glycogen (nmol glucose equivalents/mg protein) and lactate formation separately with or without glucose "
            "(nmol/min/mg protein). Uptake, intracellular stock and net release remain distinct. Exclude 2DG, which the model does not represent. "
            "Also report signs and the 2.5 versus 25 mM preconditioning contrast at 5 mM assay glucose. "
            "Residual glucose at 5 and 2.5 mM is an additional known target. Never score the 25 mM anchor.",
            sha256=digest(dest / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
