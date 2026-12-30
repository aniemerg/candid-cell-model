"""Freeze growth, medium lactate and total ATP in HeLa with glutamine.

No hANT transcription law is assumed. The independent experiment tests
energy supply when glycolysis is restricted. Enzyme activity factors map
to ATP synthase assembly, not the translocase. See data/fuel/README.md.
"""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela import fuel, lower
from runs.hela.cell import Cell, CellConfig, Condition, s
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "hant"
MINUTES = (5.0, 15.0, 30.0, 60.0, 120.0)
BATHS = ("CTRL", "GLN")


def options():
    w = s.Exposure(initial_cells=50000.0, medium_ml=2.0)
    ref = fuel.responsive(CellConfig(well=w, finite_glucose=True, finite_organic_acids=True))
    for name, cfg, glc, gln in (
        ("responsive", ref, 25.0, 2.0),
        ("lower", replace(ref, lower_path=lower.Parameters()), 25.0, 2.0),
        ("low_glucose", ref, 5.5, 2.0),
        ("rich", ref, 25.0, 4.0),
        ("dense", replace(ref, well=replace(w, initial_cells=500000.0)), 25.0, 2.0),
        ("high_GLS", replace(ref, fuel=replace(ref.fuel, capacity="high")), 25.0, 2.0),
        ("fixed_demand", replace(ref, fuel=replace(ref.fuel, feedback=0.0)), 25.0, 2.0),
        ("Zhao", replace(ref, energy=CellConfig().energy), 25.0, 2.0),
        ("original", CellConfig(well=w, finite_glucose=True, finite_organic_acids=True), 25.0, 2.0),
    ):
        yield name, cfg, glc, gln


def record(name, cfg, bath, h, s, t, rr):
    cells = rr["cells"]
    protein = cells * rr["protein_pg"] * 1e-9
    return dict(
        scenario=name,
        medium=bath,
        adaptation_h=h,
        remaining=s,
        drug_min=t,
        cells=cells,
        growth_h=rr["growth_h"],
        protein_mg=protein,
        biomass_fold=rr["relative_protein_biomass"],
        glucose_mM=rr["glucose_mM"],
        glutamine_mM=rr.get("glutamine_mM"),
        lactate_mM=rr["medium_lactate_mM"],
        lactate_pmol=rr["lactate_out_pmol"],
        ATP_nmol_mg=(rr["cyt_atp_fmol"] + rr["matrix_atp_fmol"]) * 1e3 / rr["protein_pg"],
        oxygen_fmol_h=rr["oxygen_fmol_h"],
        translation_aa_s=rr["translation_aa_s"],
        glutamine_carbon_error_pmol=rr.get("gln_carbon_error_pmol"),
        nitrogen_error_pmol=rr.get("nitrogen_error_pmol"),
        energy_error_fmol=rr["energy_error_fmol"],
        carbon_error_pmol=rr["carbon_error_pmol"],
        min_metabolites_fmol=rr["min_metabolites_fmol"],
    )


def simulate(name, cfg, glc, gln):
    intervals = []
    data = []
    c = Cell(cfg)
    for bath in BATHS:
        u = Condition(glucose_mM=glc if bath == "CTRL" else 0.0, glutamine_mM=gln)
        tr = c.integrate([0.0, 1.0, 6.0, 12.0, 24.0], u)
        for h in (24, 48):
            if h == 48:
                tr = tr.continue_with([24.0, 25.0, 30.0, 36.0, 48.0], u, renew_carbon=True)
            rows = tr.rows()
            a, b = rows[0], rows[-1]
            y = record(name, cfg, bath, h, 1.0, 0.0, b)
            data.append(y)
            delta = (b["lactate_out_pmol"] - a["lactate_out_pmol"]) / (1.0e6 * cfg.well.medium_ml)
            intervals.append(
                dict(
                    scenario=name,
                    medium=bath,
                    end_h=h,
                    glucose_start_mM=a["glucose_mM"],
                    lactate_start_mM=a["medium_lactate_mM"],
                    lactate_change_mM=delta,
                    end_protein_mg=y["protein_mg"],
                    start_cells=a["cells"],
                    end_cells=b["cells"],
                    biomass_fold=b["relative_protein_biomass"],
                    lactate_mM_per_mg=delta / y["protein_mg"],
                    glucose_end_mM=b["glucose_mM"],
                    glutamine_end_mM=b.get("glutamine_mM"),
                )
            )
            # Exposure duration is unreported. Use a matched time for
            # untreated controls. Test all five windows in one integration.
            if not cfg.fuel:
                continue
            for remaining in (1.0, 0.0, 0.1, 0.5) if name == "responsive" else (1.0, 0.0):
                v = replace(u, activity=(("ATP5F1A", remaining),))
                after = tr.continue_with([h + m / 60.0 for m in MINUTES], v)
                for t, r in zip(MINUTES, after.rows(), strict=True):
                    data.append(record(name, cfg, bath, h, remaining, t, r))
    return intervals, data


def forecast(folder=LOCK):
    intervals = []
    data = []
    for name, cfg, glc, gln in options():
        x, y = simulate(name, cfg, glc, gln)
        intervals.extend(x)
        data.extend(y)
        print(name, [round(r["biomass_fold"], 4) for r in x], flush=True)
    write(folder / "culture.csv", intervals)
    write(folder / "ATP.csv", data)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1098/rsob.150108",
            target="HeLa Fig 3a total SRB protein relative to 0 h, 3b [lactate] change/endpoint SRB "
            "protein relative to CTRL first window, 3d ATP/Bradford protein normalized to CTRL DMSO.",
            primary="responsive",
            culture="Illustrative 50000 cells, 2 mL complete 25 mM glucose or 0 mM, 2 mM gln, "
            "no pyruvate, fresh carbon medium at 24 h per general protocol. No added q. "
            "Exact concentrations and plating geometry unreported. Include 5.5 mM glucose, "
            "4 mM glutamine and higher starting density sensitivities.",
            drug="Primary after 24 h adaptation and 30 min exposure. Vehicle compared with complete "
            "loss of ATP synthase activity for both oligomycin levels (1 and 2.5 µM). "
            "No concentration-response data. Explore 48 h and 5–120 min, 10% and 50% residual. "
            "Omit this intervention for the original projection because it lacks the activity target.",
            score="MAE on non-anchor fold values per panel. Within-condition drug ratios separately. "
            "Benchmark no change and original (a,b only). Interpret units only as relative unless "
            "explicit reference printed. Do not fit unknown normalizations to observed targets.",
            exposure="Protocol, axes and paper title known. Metadata researcher separately saw automated "
            "descriptions. Numeric outcomes not used or passed to the model author before freeze.",
            culture_sha256=digest(folder / "culture.csv"),
            ATP_sha256=digest(folder / "ATP.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
