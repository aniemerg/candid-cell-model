"""Conditional cross-pathway transfer to serum-free HeLa with daily queuine.

The local cell is unchanged. Dose medium q by concentration increments with
no replacement or dilution. Report well concentrations and several explicit
divisors for nutrient removal. Hold numerical figure values until forecast.
"""

from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

from runs.hela import fuel, lower
from runs.hela.cell import Cell, CellConfig, Condition, met, s
from runs.hela.crowding import Limit
from runs.hela.preparations import PREPARATIONS
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "q_fuel"
DOSES = (0.0, 1000.0)
AREA = 1.0
SEED = {"count": 3.0e4, "medium": 7.0e4}


def setup(tag, protocol, dose):
    n = SEED[protocol] * AREA
    volume = {"shallow": 0.1, "deep": 0.4}.get(tag, 0.2) * AREA
    # Generic DMEM/F12 formulation, not a verified UltraCULTURE lot.
    g, p = ({"low": (5.5, 0.0), "high": (25.0, 0.0), "no_pyruvate": (17.5, 0.0)}).get(
        tag, (17.5, 0.5)
    )
    buffered = tag == "buffered"
    cfg = fuel.responsive(
        CellConfig(
            well=s.Exposure(base_nm=dose, initial_cells=n, medium_ml=volume),
            finite_glucose=not buffered,
            finite_organic_acids=not buffered,
        )
    )
    cfg = PREPARATIONS["early" if tag == "early" else "late"].configure(cfg, cells=n)
    if tag == "storage":
        cfg = lower.storage_response(cfg)
    if tag == "density":
        # Borrow an initial occupancy *fraction* for the counting plate,
        # scaling the ratio for the denser metabolite experiment.
        cfg = replace(cfg, growth_limit=Limit(11.13781396 * 3.0e4 / n))
    if tag in ("eight", "neutral", "empirical"):
        cfg = replace(cfg, translation=replace(cfg.translation, decoding=tag))
    if tag == "faster":
        cfg = replace(cfg, translation=replace(cfg.translation, speed_aa_s=10.99774291))
    # Additional conditional alternatives from the Tuorto optical and
    # faster-elongation fits. Only SF has its initiation demand reduced.
    init = 1.0 if dose else {"initiation": 0.5168873101, "faster": 0.782002706}.get(tag, 1.0)
    cond = Condition(glucose_mM=g, glutamine_mM=2.0, pyruvate_mM=p, initiation=init)
    return cfg, cond


def activity(c, r):
    # LDH assay NADH and pyruvate in µM, 20 µg lysate. Assume rapid
    # equilibrium, no product, no high-substrate inhibition or enzyme
    # inactivation in extraction. Mixed tetramers use per-site constants.
    a, m, b = met.complexes(
        r["LDHA_chains"], r["LDHB_chains"], r["ldha_a4_u"] * c.context.copies_per_u, c.a4_eligible
    )
    val = sum(
        met.ldh_rate(30000.0, 0.0, 6600.0, 0.0, c.met.k, sites, constants)
        for sites, constants in ((4 * a + 3 * m, met.LDHA), (4 * b + m, met.LDHB))
    )
    return val * 60 * 1000 / r["protein_pg"]


def record(tag, protocol, dose, c, u, r):
    t = r["time_h"]
    n = r["cells"]
    v = c.well.medium_ml
    n0 = c.well.initial_cells
    navg = r["cell_hours"] * n0 / t if t else n0
    d = dict(
        scenario=tag,
        protocol=protocol,
        dose_nM=dose,
        hours=t,
        cells=n,
        cells_cm2=n / AREA,
        cells_mL=n / v,
        fold=n / n0,
        average_cells=navg,
        medium_mL=v,
        initial_glucose_mM=u.glucose_mM,
        initial_glutamine_mM=u.glutamine_mM,
        initial_pyruvate_mM=u.pyruvate_mM,
        LDH_nmol_min_mg=activity(c, r),
        ATP_nmol_mg=(r["cyt_atp_fmol"] + r["matrix_atp_fmol"]) * 1000 / r["protein_pg"],
        glutamate_upper_mM=r["glutamate_loss_pmol"] / (1.0e6 * v),
        ammonium_upper_mM=r["ammonium_pmol"] / (1.0e6 * v),
    )
    for key in (
        "protein_pg",
        "translation_aa_s",
        "ribosomes",
        "free_ribosomes",
        "growth_h",
        "fraction_His",
        "fraction_Asn",
        "fraction_Asp",
        "fraction_Tyr",
        "medium_q_pmol",
        "glucose_mM",
        "glutamine_mM",
        "medium_lactate_mM",
        "medium_pyruvate_mM",
        "oxygen_fmol_h",
        "glucose_in_fmol_h",
        "lactate_out_fmol_h",
        "gln_in_fmol_h",
        "gls_fmol_h",
        "energy_error_fmol",
        "translation_error_fmol",
        "carbon_error_pmol",
        "gln_carbon_error_pmol",
        "nitrogen_error_pmol",
        "protein_error_pg",
        "well_error_pmol",
        "min_metabolites_fmol",
        "min_energy_fmol",
    ):
        d[key] = r[key]
    for a, b in dict(
        glucose="glucose_net_pmol",
        lactate="lactate_out_pmol",
        glutamine="glutamine_in_pmol",
        glutamate="glutamate_loss_pmol",
        ammonia="ammonium_pmol",
    ).items():
        d[a + "_change_mM"] = r[b] / (v * 1.0e6)
        d[a + "_start"] = r[b] / n0
        d[a + "_mean"] = r[b] / navg
        d[a + "_end"] = r[b] / n
        d[a + "_nmol_mg"] = r[b] * 1.0e6 / (n * r["protein_pg"])
    return d


def simulate(tag, protocol, dose):
    cfg, u = setup(tag, protocol, dose)
    c = Cell(cfg)
    data = []
    days = 5 if protocol == "count" else 3
    for day in range(days):
        times = day * 24 + np.array((0.0, 1.0, 6.0, 12.0, 18.0, 24.0))
        if day == 0:
            tr = c.integrate(times, u)
        else:
            tr = tr.continue_with(
                times[1:],
                u,
                add_q_nM=dose,
                renew_carbon=(tag == "daily_medium" and protocol == "count"),
            )
        data.extend(record(tag, protocol, dose, c, u, r) for r in tr.rows())
    return data


def forecast(folder=LOCK):
    data = []
    for tag in (
        "reference",
        "neutral",
        "early",
        "eight",
        "empirical",
        "density",
        "initiation",
        "faster",
        "deep",
        "shallow",
        "low",
        "high",
        "no_pyruvate",
        "storage",
        "buffered",
        "daily_medium",
    ):
        for protocol in SEED:
            if protocol == "medium" and tag == "daily_medium":
                continue
            for dose in DOSES:
                rows = simulate(tag, protocol, dose)
                data.extend(rows)
                print(
                    tag,
                    protocol,
                    dose,
                    *(
                        round(rows[-1][k], 4)
                        for k in ("fold", "glucose_mM", "glutamine_mM", "LDH_nmol_min_mg")
                    ),
                    flush=True,
                )
    write(folder / "predictions.csv.gz", data)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.3390/nu12030871",
            target="HeLa Fig 1C cell counts, 1E LDH at 48 h, 1F–J serum-free medium measurements at 72 h. "
            "Medium exchange quantification is separate from the growth experiment. Hold Fig 3 readouts.",
            role="Cross-study quantitative transfer. Study title, methods and captions known, "
            "including no apparent proliferation difference. No numerical responses used.",
            primary="reference",
            null="neutral",
            setup="No q marks initially, supply 0 or 1 µM free q at the start and every 24 h, "
            "late q delivery, ATP-sensitive demand and extract GLS. 1 cm² representative area, "
            "0.2 mL/cm², 3e4 or 7e4 initial cells/cm². Assume 17.5 mM glucose and 0.5 mM pyruvate "
            "from generic DMEM/F12, with 2 mM added glutamine. No carbon renewal except as named. "
            "Seed and exchange schedule for LDH unknown, use counting culture at 48 h plus denser sensitivity. "
            "No acidification, glutamine decay in medium, serum carryover or death modeled.",
            score="Compare count fold over start or ratios between conditions on displayed scale. "
            "LDH activity and medium analytes first compare no q / q at matched time points. "
            "Use µmol per million if normalized counts, show start, endpoint and mean divisors. "
            "Use concentration for an extracellular level, not the amount consumed, when labelled. "
            "Report absolute mismatches when units identifiable. All modeled ammonia assigned to medium "
            "as an upper bound, all unallocated glutamate counted as an export upper bound. "
            "Do not interpret those two as measured partition coefficients.",
            sensitivity="0.1–0.4 mL/cm² and 5.5–25 mM glucose, q-preparation, eight-codon and prior "
            "empirical dwell, growth density limit, PGK refinement and SF-reduced initiation "
            "derived from another study. Match like observables, no tuning.",
            prediction_sha256=digest(folder / "predictions.csv.gz"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
