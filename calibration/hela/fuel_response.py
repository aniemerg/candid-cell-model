"""Which added oxygen source or ATP client changes the glucose response?

Wang Fig 2 is now development. Preserve mismatches to density, prior media,
and absolute units. Omit treatment pairs jointly during model selection.
"""

from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

from runs.hela import fuel, lower
from runs.hela.cell import Cell, CellConfig, Condition, s, met
from .acute_fuel import larger, smaller_store
from .acute_release import ORDER, DOSES, compare
from .measures import OUT, write, write_json

OUTDIR = OUT / "fuel_response"


def cases():
    cfg = larger(CellConfig(well=s.Exposure(), fuel=fuel.Parameters()))
    # Prespecified contrasts after original outcome release. Vary capacity,
    # bath, and concentration response separately from store pathways.
    yield "extract", cfg, 2.0, 0.0
    for f in (0.5, 1.0, 2.0, 4.0):
        variant = replace(cfg, fuel=replace(cfg.fuel, feedback=f))
        yield f"feedback_{f:g}", variant, 2.0, 0.0
    alt = replace(cfg, fuel=replace(cfg.fuel, feedback=1.0))
    for key in ("gac", "kga", "high"):
        yield key, replace(alt, fuel=replace(alt.fuel, capacity=key)), 2.0, 0.0
    yield "depleted", alt, 0.0, 0.0
    yield "no_gls", replace(alt, fuel=replace(alt.fuel, effective_gls=0.0)), 2.0, 0.0
    yield "inhibited", replace(alt, fuel=replace(alt.fuel, product_inhibition=True)), 2.0, 0.0
    yield "low_store", smaller_store(alt), 2.0, 0.0
    yield "lower", replace(alt, lower_path=lower.Parameters()), 2.0, 0.0
    yield "Zhao", replace(alt, energy=CellConfig().energy), 2.0, 0.0
    yield "gln4", alt, 4.0, 0.0
    yield "partial", alt, 2.0, 0.1
    yield (
        "rapid",
        replace(alt, metabolism=replace(alt.metabolism, mobilization_fmol_s=met.MOBILIZATION * 2)),
        2.0,
        0.0,
    )
    yield "baseline_demand", replace(alt, fuel=replace(alt.fuel, maintenance=0.5)), 2.0, 0.0
    yield "essential", replace(alt, fuel=replace(alt.fuel, maintenance=0.1)), 2.0, 0.0
    yield "adaptive", replace(alt, fuel=replace(alt.fuel, maintenance=0.1, feedback=2.0)), 2.0, 0.0


def simulate(c, label, bath, active, rtol=2e-7):
    rows = []
    for dose, cp in ORDER:
        u = Condition(
            glucose_mM=dose, glutamine_mM=bath, activity=(("PYGL", active if cp else 1.0),)
        )
        tr = c.integrate([0.0, 1 / 60, 0.5, 1.0], u, rtol=rtol)
        series = tr.rows()
        v = series[-1]
        a = dict(
            scenario=label,
            glucose_mM=dose,
            cp_uM=cp,
            glutamine_input_mM=bath,
            ATP_nmol_mg=(v["cyt_atp_fmol"] + v["matrix_atp_fmol"]) * 1000 / v["protein_pg"],
            glycogen_ug_1e5=v["glycogen_pg"] / 10.0,
        )
        for k in (
            "protein_pg",
            "intracellular_gln_mM",
            "intracellular_glu_mM",
            "gln_in_fmol_h",
            "gls_fmol_h",
            "ast_glu_fmol_h",
            "glud_fmol_h",
            "growth_h",
            "demand_factor",
            "translation_aa_s",
            "glucose_in_fmol_h",
            "lactate_out_fmol_h",
            "oxygen_fmol_h",
            "gln_oxygen_fmol_h",
            "reserve_oxygen_pmol",
            "net_glycolytic_atp_fmol_h",
            "oxidative_atp_fmol_h",
            "energy_charge",
            "ATP_availability",
            "ribosomes",
            "free_ribosomes",
            "glucose_net_pmol",
            "lactate_out_pmol",
            "glutamine_in_pmol",
            "ammonium_pmol",
            "gln_oxygen_pmol",
        ):
            a[k] = v[k]
        for k in ("min_metabolites_fmol", "min_energy_fmol", "min_expression_scale"):
            a[k] = min(r[k] for r in series)
        for k in (
            "carbon_error_pmol",
            "gln_carbon_error_pmol",
            "nitrogen_error_pmol",
            "glutamine_error_pmol",
            "translation_error_fmol",
            "energy_error_fmol",
            "protein_error_pg",
            "adenine_error_fmol",
        ):
            a[k] = max(abs(r[k]) for r in series)
        rows.append(a)
    return rows


def grouped(points):
    # Relative errors condition on 5 mM untreated. That point is always
    # present, so only 1, .25 and 0 mM are omitted in paired folds.
    candidates = ["extract", "feedback_0.5", "feedback_1", "feedback_2", "feedback_4"]
    errors = {
        (r["scenario"], r["glucose_mM"], r["cp_uM"]): abs(
            r["observed_relative"] - r["predicted_relative"]
        )
        for r in points
        if r["assay"] == "ATP"
    }
    out = []
    for dose in DOSES[1:]:
        for name in candidates:
            train = [errors[name, d, c] for d, c in ORDER if d != dose and (d, c) != (5.0, 0.0)]
            test = [errors[name, d, c] for d, c in ORDER if d == dose]
            out.append(
                dict(
                    omitted_mM=dose,
                    scenario=name,
                    train_n=len(train),
                    test_n=len(test),
                    train_mae=float(np.mean(train)),
                    test_mae=float(np.mean(test)),
                )
            )
        best = min(out[-len(candidates) :], key=lambda r: r["train_mae"])
        for row in out[-len(candidates) :]:
            row["selected"] = int(best is row)
    return out


def experiment(dest=OUTDIR):
    data = []
    for label, cfg, bath, active in cases():
        rows = simulate(Cell(cfg), label, bath, active)
        data.extend(rows)
        print(label, *[round(r["ATP_nmol_mg"], 2) for r in rows], flush=True)
    write(dest / "runs.csv", data)
    scores, points, deltas = compare(data)
    folds = grouped(points)
    write(dest / "metrics.csv", scores)
    write(dest / "points.csv", points)
    write(dest / "contrasts.csv", deltas)
    write(dest / "paired_folds.csv", folds)
    write_json(
        dest / "context.json",
        dict(
            role="Retrospective development. Wang Fig 2c,d means included.",
            source="https://doi.org/10.1038/s41467-022-33079-1",
            design="Larger Choe adenylates, 2 mM glutamine assumed unless stated. "
            "Normalize to untreated 5 mM only for the separate response score. "
            "Choose a demand exponent with both ±CP conditions for each lower glucose "
            "concentration omitted together. The 5 mM untreated anchor is used in every fold.",
            fold_mae=float(np.mean([x["test_mae"] for x in folds if x["selected"]])),
            limitations="No known DMEM formulation, initial glycogen in this preparation, "
            "drug target engagement or cell density. No measured exponent. Carbon, oxygen, "
            "and ATP ledgers are numerical checks, not extra biological outcomes.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else OUTDIR)
