"""Independent PGK1 perturbation contrast, conditioned on the HeLa extract ratio."""

from dataclasses import replace

import numpy as np

from runs.hela.cell import Cell, CellConfig, Condition, s, lower
from .measures import DATA, FROZEN, digest, read, write, write_json

LOCK = FROZEN / "pgk"
NC = "HeLa-NC"
KD = "HeLa-siPGK1"
FOLDER = DATA / "pgk"
TABLE = {(r["condition"], r["analyte"]): float(r["mean"]) for r in read(FOLDER / "table2_hela.csv")}
RESIDUAL = TABLE[KD, "PGK"] / TABLE[NC, "PGK"]
LEVELS = (2.0, 4.0, 6.0, 8.0)
TIMES = (0.0, 0.05, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0)


def matched(ctrl):
    """A sensitivity initialized from Table 1 control pools, never Table 1 KD."""
    q = {r["analyte"]: float(r["mean"]) for r in read(FOLDER / "table1_hela_nc.csv")}
    a = ctrl.energy
    return replace(
        ctrl,
        energy=replace(
            a,
            pyruvate_reference_mM=q["Pyr"],
            cyt_glucose_reference_mM=q["Glc"] / (1.0 - a.matrix_volume_fraction),
            atp_fmol=q["ATP"] * a.cell_pl,
            adp_fmol=q["ADP"] * a.cell_pl,
        ),
        # At 0.20 mM pyruvate the unmodified .35 mobility demands
        # more pyruvate export than the fed carbon budget permits.
        # Hold approximate outward drive fixed by rescaling mobility
        # inversely to the new reference pyruvate concentration.
        metabolism=replace(
            ctrl.metabolism,
            pyruvate_mobility=ctrl.metabolism.pyruvate_mobility
            * a.pyruvate_reference_mM
            / q["Pyr"],
            g6p_mM=q["G6P"] + q["F6P"],
            fbp_mM=q["FBP"],
        ),
        lower_path=replace(ctrl.lower_path, gap_mM=q["GA3P"], dhap_mM=q["DHAP"]),
    )


def options():
    ref = CellConfig(well=s.Exposure(), lower_path=lower.Parameters())
    return dict(
        reference=ref,
        lumped=replace(ref, lower_path=None),
        matched=matched(ref),
        limited=replace(ref, lower_path=replace(ref.lower_path, pgk_fraction=0.1)),
        measured_Km=replace(
            ref, lower_path=replace(ref.lower_path, bpg_K=0.00686, adp_K=0.221, pg3_K=0.186)
        ),
        finite=replace(
            ref, finite_glucose=True, finite_organic_acids=True, well=s.Exposure(medium_ml=1.0)
        ),
    )


def run(c, dose, residual, times=TIMES, **kw):
    tr = c.integrate(times, Condition(glucose_mM=dose, activity=(("PGK1", residual),)), **kw)
    data = []
    for r in tr.rows():
        n = r["cells"]
        n0 = c.well.initial_cells
        t = r["time_h"]
        nbar = r["cell_hours"] * n0 / t if t else n0
        v = c.config.energy.cell_pl
        out = dict(hours=t, cells=n, glucose_final_mM=r["glucose_mM"])
        for key, amount in (("glucose", "glucose_net_pmol"), ("lactate", "lactate_out_pmol")):
            # pmol divided by cells = µmol per million cells.
            out[key] = r[amount] / nbar
            out[key + "_start"] = r[amount] / n0
            out[key + "_end"] = r[amount] / n
            out[key + "_change_mM"] = r[amount] / (c.well.medium_ml * 1.0e6)
            out[key + "_nmol_min_mg"] = (
                r[amount] * 1.0e6 / (nbar * max(t, 1.0e-8) * 60.0 * r["protein_pg"])
            )
        out.update(
            Glc=r["free_glucose_fmol"] / v,
            G6P_F6P=r["glucose_6p_fmol"] / v,
            FBP=r.get("fbp_fmol", r["phosphorylated_glucose_fmol"]) / v,
            Pyr=r["pyruvate_fmol"] / v,
            ATP=(r["cyt_atp_fmol"] + r["matrix_atp_fmol"]) / v,
            ADP=(r["cyt_adp_fmol"] + r["matrix_adp_fmol"]) / v,
        )
        for a, b in (
            ("DHAP", "dhap"),
            ("GA3P", "gap"),
            ("BPG", "bpg"),
            ("3PG", "pg3"),
            ("2PG", "pg2"),
            ("PEP", "pep"),
        ):
            out[a] = r[b + "_fmol"] / v if b + "_fmol" in r else None
        for k in (
            "carbon_error_pmol",
            "energy_error_fmol",
            "nadh_error_fmol",
            "min_metabolites_fmol",
        ):
            out[k] = r[k]
        data.append(out)
    return data


def forecast(folder=LOCK):
    predictions, ratios, guesses = [], [], []
    for name, cfg in options().items():
        c = Cell(cfg)
        if c.met.path is not None:
            path = c.met.path
            for label, z in (("GAPDH", path.gap_v), ("PGK", path.pgk_v), ("PK", path.pk_v)):
                guesses.append(
                    dict(
                        scenario=name,
                        component=label,
                        model_max_fmol_s=z,
                        activity_nmol_min_mg=TABLE[NC, label],
                        lysate_fmol_s=TABLE[NC, label] * 0.25 / 60.0,
                        ratio=z * 60.0 / (0.25 * TABLE[NC, label]),
                        resting_BPG_uM=path.b0 * 1000.0,
                    )
                )
        for dose in LEVELS if name in ("reference", "lumped", "finite") else (6.0, 8.0):
            control = run(c, dose, 1.0)
            depleted = run(c, dose, RESIDUAL)
            for condition, block in ((NC, control), (KD, depleted)):
                predictions.extend(
                    dict(scenario=name, glucose_mM=dose, condition=condition, **r) for r in block
                )
            for a, b in zip(control[1:], depleted[1:], strict=True):
                ratios.append(
                    dict(
                        scenario=name,
                        glucose_mM=dose,
                        hours=a["hours"],
                        **{
                            k: b[k] / a[k] if a[k] else None
                            for k in (
                                "glucose",
                                "lactate",
                                "glucose_start",
                                "lactate_start",
                                "glucose_end",
                                "lactate_end",
                                "Glc",
                                "G6P_F6P",
                                "FBP",
                                "DHAP",
                                "GA3P",
                                "BPG",
                                "3PG",
                                "2PG",
                                "PEP",
                                "Pyr",
                                "ATP",
                                "ADP",
                            )
                        },
                    )
                )
        print(name, round(ratios[-1]["glucose"], 4), round(ratios[-1]["lactate"], 4), flush=True)
    for label, data in (("predictions", predictions), ("ratios", ratios), ("capacity", guesses)):
        write(folder / (label + ".csv"), data)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1074/jbc.RA119.012312",
            target="HeLa, Jin et al. 2020, Fig 8A NC and siPGK1 glucose disappearance and lactate "
            "accumulation per million cells. Table 1 cellular concentrations. Next Fig 11. "
            "No isotope inference or other cell lines.",
            input=RESIDUAL,
            units="PGK1 catalytic multiplier = KD/NC ratio in activity per mg lysate, "
            "applied to translated chains at the start of the measurement window. "
            "No claim that this is the time course of RNA or protein depletion.",
            medium="Use the general method 8 mM and six hours for central comparison. Explore 2/4/6/8 mM and 0–9 h. "
            "Use actual plotted times for series and extend the identical laws if necessary. "
            "Cell count interval mean for the main divisor. Start and endpoint sensitivities. "
            "Buffered volume except finite scenario .25M in 1 mL.",
            primary="reference",
            baseline="lumped",
            score="Absolute µmol/million cells, KD/NC fold changes vs null 1. "
            "Intermediates evaluated as KD/NC ratios at 6 h. G6P+F6P as a pooled amount. "
            "Exclude total NAD(H) vs free pool. 1,3-BPG is estimated, not measured. "
            "Shared support for cross-model comparisons, then extended panel.",
            exposure="Qualitative small flux effect known, as is 1.48–2.04 estimated BPG ratio range "
            "across cells and Table 3 reaction quotients. NC pools and lysate activity in "
            "both conditions used, Table 1 siPGK1 concentrations and figure ordinates "
            "not extracted yet. Treat as a partially exposed transfer.",
            prediction_sha256=digest(folder / "predictions.csv"),
            ratio_sha256=digest(folder / "ratios.csv"),
        ),
    )


if __name__ == "__main__":
    forecast()
