"""Disentangle residual respiration, glycolytic reserve and slow demand.

Wang 2022 and Gavaldà-Navarro 2016 are both development at this stage.
Do not interpret the alternative effective controls as measured constants.
"""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela import adaptation, fuel, lower
from runs.hela.cell import Cell, CellConfig, Condition, s
from .measures import OUT, write, write_json, native
from . import acute_release, fuel_response, hant_release

DEST = OUT / "adaptation_grid"


def options(cfg):
    p = adaptation.Parameters()
    fast = replace(p, reducible_background=0.0, reducible_growth=0.0)
    regulated = lower.storage_response(cfg, effectors=True)
    return dict(
        original=cfg,
        storage=regulated,
        lost_OCR=replace(regulated, adaptation=replace(p, leak=0.0)),
        residual_only=replace(cfg, adaptation=replace(fast, carrier=0.0, phosphorylation=0.0)),
        reserve=replace(cfg, adaptation=fast),
        slow=replace(cfg, adaptation=replace(p, carrier=0.0, phosphorylation=0.0)),
        both=replace(cfg, adaptation=p),
        coupled=replace(regulated, adaptation=p),
        no_HK=replace(regulated, adaptation=replace(p, phosphorylation=0.0)),
        no_GLUT=replace(regulated, adaptation=replace(p, carrier=0.0)),
        smaller=replace(regulated, adaptation=replace(p, phosphorylation=0.5, carrier=0.5)),
        larger=replace(regulated, adaptation=replace(p, phosphorylation=1.5, carrier=1.5)),
        maintenance=replace(regulated, adaptation=replace(p, reducible_background=0.6)),
        short=replace(regulated, adaptation=replace(p, hours=1.0)),
        long=replace(regulated, adaptation=replace(p, hours=12.0)),
    )


def response(tag, cfg, glucose, rtol=2.0e-7):
    c = Cell(cfg)
    cond = Condition(glucose_mM=glucose, glutamine_mM=2.0)
    run = c.integrate([0.0, 1.0, 6.0, 12.0, 24.0], cond, rtol=rtol)
    before = run.rows()
    result = []
    for remaining in (1.0, 0.0):
        after = run.continue_with(
            [24 + v / 60.0 for v in (1.0, 5.0, 15.0, 30.0)],
            replace(cond, activity=(("ATP5F1A", remaining),)),
            rtol=rtol,
        )
        for r in (before if remaining == 1.0 else []) + after.rows():
            z = dict(
                scenario=tag,
                medium="CTRL" if glucose else "GLN",
                remaining=remaining,
                hours=r["time_h"],
                ATP_nmol_mg=1000 * (r["cyt_atp_fmol"] + r["matrix_atp_fmol"]) / r["protein_pg"],
            )
            for k in (
                "growth_h",
                "relative_protein_biomass",
                "protein_pg",
                "translation_aa_s",
                "requested_growth_h",
                "adapted",
                "demand_factor",
                "background_request",
                "glucose_in_fmol_h",
                "lactate_out_fmol_h",
                "HK_fmol_h",
                "PFK_fmol_h",
                "gls_fmol_h",
                "intracellular_gln_mM",
                "intracellular_glu_mM",
                "nadh_uM",
                "redox_ratio",
                "oxygen_fmol_h",
                "additional_uncoupled_oxygen_fmol_h",
                "oxidative_atp_fmol_h",
                "net_glycolytic_atp_fmol_h",
                "energy_charge",
                "energy_error_fmol",
                "carbon_error_pmol",
                "gln_carbon_error_pmol",
                "nitrogen_error_pmol",
                "translation_error_fmol",
                "min_energy_fmol",
                "min_metabolites_fmol",
            ):
                z[k] = r.get(k)
            result.append(z)
    return result


def summarize(data):
    _, _, a = hant_release.released()
    scores = []
    for tag in dict.fromkeys(x["scenario"] for x in data):
        vals = {
            (x["medium"], x["remaining"]): x
            for x in data
            if x["scenario"] == tag and x["hours"] == 24.5
        }
        y, p = [], []
        for m in ("CTRL", "GLN"):
            for name in hant_release.TREAT:
                if m == "CTRL" and name == "DMSO":
                    continue
                u = float(name == "DMSO")
                y.append(a[m, name] / a["CTRL", "DMSO"])
                p.append(vals[m, u]["ATP_nmol_mg"] / vals["CTRL", 1.0]["ATP_nmol_mg"])
        z = dict(scenario=tag, **native(p, y), fed_oligo=p[0], GLN=p[2], GLN_oligo=p[3])
        for k in ("translation_aa_s", "lactate_out_fmol_h", "glucose_in_fmol_h", "oxygen_fmol_h"):
            z[k + "_ratio"] = vals["CTRL", 0.0][k] / vals["CTRL", 1.0][k]
        scores.append(z)
    return scores


def experiment(dest=DEST):
    results, acute = [], []
    cfg = fuel.responsive(
        CellConfig(
            well=s.Exposure(initial_cells=50000.0, medium_ml=2.0),
            finite_glucose=True,
            finite_organic_acids=True,
        )
    )
    a = fuel.responsive(CellConfig(well=s.Exposure()))
    for tag, c in options(cfg).items():
        for g in (25.0, 0.0):
            results.extend(response(tag, c, g))
        row = summarize(results)[-1]
        print(
            tag,
            *(round(row[k], 5) for k in ("mae", "fed_oligo", "GLN", "lactate_out_fmol_h_ratio")),
            flush=True,
        )
        if tag in (
            "original",
            "storage",
            "reserve",
            "both",
            "coupled",
            "smaller",
            "larger",
            "maintenance",
            "short",
            "long",
        ):
            acute.extend(fuel_response.simulate(Cell(options(a)[tag]), tag, 2.0, 0.0))
    write(dest / "hant_metrics.csv", summarize(results))
    write(dest / "hant.csv", results)
    write(dest / "acute.csv", acute)
    scores, points, deltas = acute_release.compare(acute)
    write(dest / "acute_metrics.csv", scores)
    write(dest / "acute_points.csv", points)
    write_json(
        dest / "context.json",
        dict(
            role="Post-release development only. No ECAR study points used.",
            design="Repeat Fig 3d ATP control-normalized 24 h + 30 min challenge including "
            "the unresolved relative biology of two oligomycin doses, each assigned complete block. "
            "Repeat Wang acute glucose series unchanged. Preserve the ATP and O2 divergence.",
            conditional="Leak resolution uses the HeLa control Hu Fig 5C bars, medium unlike this. "
            "Slow adaptation scales growth-related transcription and initiation and a share "
            "of non-translation ATP consumption. Compare with the acute experiment as its "
            "physiological drivers have no causal validation here. No death or synthesis of new "
            "unaccounted ATP and no forced biomass endpoint.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
