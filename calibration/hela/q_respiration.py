"""Forecast intact respiration and whole-well ATP after 48 h of free q.

Hayes, doi 10.3390/nu12030871, Fig 3. Compare ratios between the two arms
because the oxygraph, luminescence and incubation have distinct normalizations.
"""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela import adaptation, lower
from runs.hela.cell import Cell, Condition
from runs.hela.crowding import Limit
from .measures import FROZEN, digest, write, write_json
from .q_fuel import setup, DOSES

LOCK = FROZEN / "q_respiration"


def preparation(tag, dose):
    cfg, u = setup(
        "reference" if tag != "neutral" else "neutral",
        "medium" if tag == "dense" else "count",
        dose,
    )
    if tag != "original":
        cfg = replace(
            lower.storage_response(cfg, effectors=True), adaptation=adaptation.Parameters()
        )
    if tag == "slower":
        cfg = replace(cfg, growth_limit=Limit(basal_fraction=0.022751205 / cfg.well.c.growth))
    if tag == "deep":
        cfg = replace(cfg, well=replace(cfg.well, medium_ml=0.5))
    return cfg, u


def culture(cfg, u, dose, rtol=2e-7):
    c = Cell(cfg)
    tr = c.integrate([0, 24], u, rtol=rtol)
    return tr.continue_with([48], add_q_nM=dose, rtol=rtol)


def run(tag, dose, cfg, u, exposure=5.0, *, fed=False, rtol=2e-7):
    tr = culture(cfg, u, dose, rtol)
    end = tr.rows()[-1]
    t = 48.0 + exposure / 60
    # Approximate a wash by renewal in the active bath volume per cell.
    # The chamber has no listed added C substrate at basal. Use intact
    # cells, not the permeabilized glutamate/malate challenge of Fig 3J.
    bath = u if fed else Condition(glucose_mM=0.0, glutamine_mM=0.0)
    wash = tr.continue_with([t], bath, renew_carbon=not fed, rtol=rtol)
    drug = wash.continue_with([t + 5 / 60], replace(bath, activity=(("ATP5F1A", 0.0),)), rtol=rtol)
    b, l = wash.rows()[-1], drug.rows()[-1]
    a = end["cyt_atp_fmol"] + end["matrix_atp_fmol"]
    # 1 fmol/cell/h = (1e6 / 1e3) / 3600 pmol/s/10^6
    c, d = [v["oxygen_fmol_h"] / 3.6 for v in (b, l)]
    yield_o2 = end.get("q_yield_ATP_per_O2", cfg.energy.atp_per_oxygen)
    return dict(
        scenario=tag,
        dose_nM=dose,
        basal_pmol_s_million=c,
        leak_pmol_s_million=d,
        sensitive_pmol_s_million=c - d,
        leak_fraction=d / c if c else None,
        ATP_fmol=a,
        ATP_nmol_mg=a * 1e3 / end["protein_pg"],
        ATP_well_pmol=a * end["cells"] / 1000,
        cells=end["cells"],
        q_His=end["fraction_His"],
        q_Asn=end["fraction_Asn"],
        q_Asp=end["fraction_Asp"],
        q_Tyr=end["fraction_Tyr"],
        before_oxygen_pmol_s_million=end["oxygen_fmol_h"] / 3.6,
        substrate_ATP_per_O=yield_o2 / 2,
        substrate_ATP_per_O2=yield_o2,
        basal_min=exposure,
        drug_min=5,
        with_carbon=int(fed),
        ATP_before_drug=b["cyt_atp_fmol"] + b["matrix_atp_fmol"],
        ATP_after_drug=l["cyt_atp_fmol"] + l["matrix_atp_fmol"],
        energy_error_fmol=max(abs(z["energy_error_fmol"]) for z in (end, b, l)),
        carbon_error_pmol=max(abs(z["carbon_error_pmol"]) for z in (end, b, l)),
        min_energy_fmol=min(z["min_energy_fmol"] for z in (end, b, l)),
    )


def forecast(folder=LOCK):
    rows = []
    for tag in (
        "coupled",
        "original",
        "neutral",
        "dense",
        "deep",
        "slower",
        "quick",
        "late",
        "fed",
    ):
        for dose in DOSES:
            cfg, u = preparation(tag, dose)
            p = run(tag, dose, cfg, u, {"quick": 1, "late": 15}.get(tag, 5), fed=tag == "fed")
            print(
                tag,
                dose,
                *(
                    round(p[k], 5)
                    for k in ("basal_pmol_s_million", "leak_pmol_s_million", "ATP_well_pmol")
                ),
                flush=True,
            )
            rows.append(p)
    write(folder / "predictions.csv", rows)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.3390/nu12030871",
            role="Conditional quantitative transfer to Fig 3C,D,E. Fig 1C, E–J known. Title, "
            "methods and Fig 3 caption disclose direction of some effects. No Fig 3 amplitudes used.",
            primary="coupled",
            control="neutral",
            original="original",
            design="48 h ±1 µM q, added daily. Use the Fig 1 counting protocol as primary. "
            "For C,D,E, wash intact cells into no glucose, pyruvate or glutamine, wait "
            "five min then inhibit ATP synthase for five min. MiR05 composition otherwise "
            "unmodeled. Unknown harvest selection, equilibration time, altered density, "
            "residual medium, nonmitochondrial O2 or activity of other fuels. Retain q and "
            "assume negligible impact of geometry in this brief interval. Fed and timing scenarios.",
            score="Compare C and D as pmol O2 per s per million and no q / q ratios. Treat E "
            "as derived, D/C leak fraction secondary, report opposite or zero changes. "
            "No targeted uncoupling or ETC complex assay in this version.",
            reserve="Keep K,L,M held after C,D,E. M CellTiter-Glo relative whole-well ATP, "
            "per-cell and protein normalization as sensitivities. K ATP/O per atom "
            "conditional on the effective yield carrying from intact cells to the "
            "permeabilized substrate pulse. No kinetic L prediction for permeabilized cells.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
