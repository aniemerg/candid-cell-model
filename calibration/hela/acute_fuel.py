"""Blind the quantitative paired sugar and ATP series until the scenario set is fixed."""

from dataclasses import replace

from runs.hela.cell import Cell, CellConfig, Condition, met, s
from .measures import DATA, FROZEN, digest, read, write, write_json

LOCK = FROZEN / "acute_fuel"
# Measured whole-cell mM from Choe et al. 2025 Data S1 (DMEM, 25 mM glucose).
# Do not impose their total NAD ratio on the explicitly *free* pool.
CHOE = (4.108364215074745, 0.4700754947172376, 0.19094658940993774)
# 72 nmol glucose equivalents / mg extracted protein at 25 mM × 250 pg
# protein/cell. 1 nmol/mg = 0.001 fmol/pg. Anhydroglucose mass.
MARIN = 72.0 * 0.25 * met.RESIDUE_PG


def larger(cfg):
    p = cfg.energy
    atp, adp, amp = [x * p.cell_pl for x in CHOE]
    return replace(cfg, energy=replace(p, atp_fmol=atp, adp_fmol=adp, amp_fmol=amp))


def smaller_store(cfg):
    return replace(
        cfg, metabolism=replace(cfg.metabolism, fed_glycogen_pg=MARIN, initial_glycogen_pg=MARIN)
    )


def options():
    ref = CellConfig(well=s.Exposure())
    return dict(
        reference=(ref, 0.0),
        partial=(ref, 0.5),
        no_effect=(ref, 1.0),
        concentrated=(larger(ref), 0.0),
        low_store=(smaller_store(ref), 0.0),
        small_concentrated=(smaller_store(larger(ref)), 0.0),
        slow=(
            replace(
                ref, metabolism=replace(ref.metabolism, mobilization_fmol_s=met.MOBILIZATION / 5)
            ),
            0.0,
        ),
        batch=(
            replace(
                ref,
                finite_glucose=True,
                finite_organic_acids=True,
                well=s.Exposure(initial_cells=500000.0, medium_ml=1.0),
            ),
            0.0,
        ),
    )


def forecast(folder=LOCK):
    rows = []
    for name, (cfg, remaining) in options().items():
        c = Cell(cfg)
        for r in read(DATA / "acute_fuel/conditions.csv"):
            dose = float(r["glucose_initial_mM"])
            cp = float(r["CP91149_external_uM"])
            active = remaining if cp else 1.0
            tr = c.integrate([0.0, 1.0], Condition(glucose_mM=dose, activity=(("PYGL", active),)))
            v = tr.rows()[-1]
            rows.append(
                dict(
                    scenario=name,
                    glucose_mM=dose,
                    cp_uM=cp,
                    PYGL_residual=active,
                    ATP_nmol_mg=(v["cyt_atp_fmol"] + v["matrix_atp_fmol"])
                    * 1.0e3
                    / v["protein_pg"],
                    glycogen_ug_1e5=v["glycogen_pg"] / 10.0,
                    adenylate_charge=v["energy_charge"],
                    oxygen_fmol_h=v["oxygen_fmol_h"],
                    glucose_residual_mM=v["glucose_mM"],
                    lactate_fmol_h=v["lactate_out_fmol_h"],
                    protein_pg=v["protein_pg"],
                    translation_aa_s=v["translation_aa_s"],
                )
            )
        print(name, round(rows[-1]["ATP_nmol_mg"], 4), flush=True)
    write(folder / "predictions.csv", rows)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1038/s41467-022-33079-1",
            endpoint="HeLa, Fig 2c ATP measured by luciferase after extraction, nmol/mg protein. "
            "Fig 2d glycogen mass per 100000 cells. 1 h, 0/0.25/1/5 mM glucose. "
            "Both ±50 µM CP91149. No 2-DG or oligomycin in this computation.",
            primary="reference",
            other=list(options()),
            bounds="Primary CP91149 effect is idealized complete block of modeled phosphorylase. "
            "Partial and null alternatives bound interpretation, without assuming target "
            "engagement from nominal bath dose. No claim of selectivity.",
            readout="Score all eight means separately for each analyte. Compare trajectories "
            "relative to the untreated 5 mM mean excluding that anchor, and treatment minus "
            "control contrasts within glucose levels. Baseline equals the initial predicted "
            "amount at all doses, relative response one. Missing data stay missing.",
            history="Nominal starts as in fed 10 mM glucose reference. 19 pg/cell or "
            "72 nmol glucosyl/mg protein, Zhao or Choe (25 mM) adenylates. "
            "Glucose buffered except batch case. No added modeled glutamine, "
            "medium composition and effective number per mL unresolved.",
            exposure="Qualitative consumption of glycogen and study title known. "
            "Excel text labels and axes known, original numeric sheets not examined.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast()
