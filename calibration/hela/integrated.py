"""One cell across medium switches, enzyme targets and chemical forms.

The perturbations in this module are counterfactual. Compare with the
separate study-specific assays before drawing a biological conclusion.
BDF is used because second-scale energy and hour-scale protein stocks
evolve together. A second implicit method addresses numerical uncertainty.
"""

from dataclasses import asdict, replace
import math

import numpy as np

from runs.hela.cell import Cell, CellConfig, Condition, s, en, met
from runs.hela.context import Context
from runs.hela.profile import load_profile
from .measures import DATA, OUT, write, read, write_json, native, trajectory
from .qdata import TIMES, DOSES, LABELS, assays

GRID = (
    0.0,
    1 / 3600,
    10 / 3600,
    30 / 3600,
    120 / 3600,
    300 / 3600,
    530 / 3600,
    0.25,
    0.5,
    1.0,
    1.5,
    2.0,
    3.0,
    4.0,
    6.0,
    8.0,
    16.0,
    24.0,
    36.0,
    48.0,
)
BALANCES = (
    "well_error_pmol",
    "adenine_error_fmol",
    "energy_error_fmol",
    "carbon_error_pmol",
    "translation_error_fmol",
    "ribosome_error",
    "protein_error_pg",
    "glycogen_error_fmol",
    "nadh_error_fmol",
)
METRICS = (
    "time_h",
    "cells",
    "growth_h",
    "protein_pg",
    "translation_aa_s",
    "polysomes",
    "free_ribosomes",
    "fraction_His",
    "fraction_Asn",
    "fraction_Asp",
    "fraction_Tyr",
    "decoder_ready_u",
    "adjusted_ready_u",
    "tgt_u",
    "active_qng1_u",
    "cytosol_q_pmol",
    "cytosol_Q_pmol",
    "cytosol_Q5MP_pmol",
    "medium_q_pmol",
    "medium_Q_pmol",
    "glucose_mM",
    "glucose_in_fmol_h",
    "lactate_out_fmol_h",
    "energy_charge",
    "cyt_atp_fmol",
    "matrix_atp_fmol",
    "ATP_availability",
    "pyruvate_fmol",
    "glycogen_pg",
    "lactate_fmol",
    "nadh_uM",
    "nad_uM",
    "translation_atp_fmol",
    "salvage_atp_fmol",
)
COMPARABLE = (
    "fraction_His",
    "fraction_Asn",
    "fraction_Asp",
    "fraction_Tyr",
    "adjusted_ready_u",
    "tgt_u",
    "cyt_atp_fmol",
    "matrix_atp_fmol",
    "glucose_mM",
    "energy_charge",
    "growth_h",
    "protein_pg",
    "cytosol_q_pmol",
    "cytosol_Q5MP_pmol",
    "medium_Q_pmol",
    "pyruvate_fmol",
    "glycogen_pg",
    "lactate_fmol",
    "nadh_uM",
    "nad_uM",
)


def perturbations(config):
    """Time schedule is explicit. Severely energy-starved runs are short."""
    w = config.well
    q10 = replace(w, base_nm=10.0, nucleoside_nm=0.0)
    Q250 = replace(q10, base_nm=0.0, nucleoside_nm=250.0)
    fed = Condition()
    acute = tuple(h for h in GRID if h <= 0.25)

    def control(well, **kw):
        return replace(config, well=well, **kw)

    for name, well in (
        ("fed", q10),
        ("no_queuine", replace(q10, base_nm=0.0)),
        ("q10_qng1_null", replace(q10, genotype="QNG1_KO")),
        ("q10_carrier_null", replace(q10, genotype="SLC35F2_KO")),
        ("q10_qtrt1_null", replace(q10, genotype="QTRT1_KO")),
        ("Q250", Q250),
        ("Q250_qng1_null", replace(Q250, genotype="QNG1_KO")),
        ("Q250_carrier_null", replace(Q250, genotype="SLC35F2_KO")),
    ):
        yield name, control(well), fed, GRID
    yield "Q250_kinase_off", control(Q250), Condition(activity=(("kinase", 0.0),)), GRID
    yield "no_TGT_catalysis", control(q10), Condition(activity=(("QTRT1", 0.0),)), GRID
    yield "no_new_TGT", control(q10), Condition(loading=(("QTRT1", 0.0), ("QTRT2", 0.0))), GRID
    yield "no_QNG1_transcription", control(Q250), Condition(transcription=(("QNG1", 0.0),)), GRID
    yield (
        "translation_runoff",
        control(q10),
        Condition(initiation=0.0),
        tuple(t for t in GRID if t <= 4.0),
    )
    yield "batch_glucose", control(q10, finite_glucose=True), fed, GRID
    yield (
        "batch_glucose_lactate",
        control(q10, finite_glucose=True, finite_organic_acids=True),
        fed,
        GRID,
    )
    yield "GYS1_off", control(q10), Condition(activity=(("GYS1", 0.0),)), GRID
    yield "growth_scale", control(replace(q10, c=Context(doubling_h=30.0))), fed, GRID
    for name, change in (
        ("glucose_withdrawn", dict(glucose_mM=0.0)),
        ("no_O2", dict(oxygen_mM=0.0)),
        ("GLUT1_off", dict(activity=(("SLC2A1", 0.0),))),
        ("HK_off", dict(activity=(("HK1", 0.0), ("HK2", 0.0)))),
        ("LDHA_off", dict(activity=(("LDHA", 0.0),))),
        ("LDHA_half", dict(activity=(("LDHA", 0.5),))),
        ("LDHB_off", dict(activity=(("LDHB", 0.0),))),
        ("all_LDH_off", dict(activity=(("LDHA", 0.0), ("LDHB", 0.0)))),
        ("MCT_off", dict(activity=(("SLC16A1", 0.0), ("SLC16A3", 0.0)))),
        ("shuttle_off", dict(activity=(("MDH1", 0.0),))),
        ("GAPDH_off", dict(activity=(("GAPDH", 0.0),))),
        ("PYGL_off", dict(glucose_mM=0.0, activity=(("PYGL", 0.0),))),
        ("PFKP_off", dict(activity=(("PFKP", 0.0),))),
    ):
        yield name, control(q10), Condition(**change), acute
    yield "large_proteome", control(replace(q10, c=Context(size_scale=1.25))), fed, GRID
    yield "small_proteome", control(replace(q10, c=Context(size_scale=0.75))), fed, GRID


def summary(name, rows):
    return dict(scenario=name, **{k: rows[-1][k] for k in METRICS})


def budgets(name, rows):
    return dict(
        scenario=name,
        n_samples=len(rows),
        **{k: max(abs(r[k]) for r in rows) for k in BALANCES},
        **{
            k: min(r[k] for r in rows)
            for k in (
                "min_physical",
                "min_energy_fmol",
                "min_metabolites_fmol",
                "min_protein_u",
                "min_expression_scale",
                "free_ribosomes",
            )
        },
        max_runoff_excess=max(r["runoff_excess"] for r in rows),
    )


def expose(config, folder, refine=True):
    from cellmodel import U

    profiles, limits, summaries, inventory, stability = [], [], [], [], []
    settings = {}
    for name, c, condition, grid in perturbations(config):
        cell = Cell(c)
        trace = cell.integrate(grid, condition)
        rows = trace.rows()
        settings[name] = dict(setup=asdict(c), condition=asdict(condition), hours=grid)
        profiles.extend(dict(scenario=name, **r) for r in rows)
        limits.append(budgets(name, rows))
        summaries.append(summary(name, rows))
        if name in ("fed", "no_TGT_catalysis", "no_new_TGT", "Q250_qng1_null", "LDHA_off"):
            for i, t in enumerate(grid):
                if t in (0.0, 0.25, 4.0, 24.0, 48.0):
                    for stock, value in sorted(trace.amounts(i).items(), key=lambda p: p[0].key):
                        inventory.append(
                            dict(
                                scenario=name,
                                time_h=t,
                                stock=stock.key,
                                amount_u=float((value / U).value),
                                amol_per_u=cell.context.cytosol_pl,
                            )
                        )
        if refine and name in (
            "fed",
            "glucose_withdrawn",
            "Q250_qng1_null",
            "LDHA_off",
            "all_LDH_off",
            "no_new_TGT",
        ):
            fine = cell.integrate(grid, condition, method="Radau", rtol=2e-9).rows()
            for key in COMPARABLE:
                diff = np.abs([r[key] - f[key] for r, f in zip(rows, fine, strict=True)])
                stability.append(
                    dict(
                        scenario=name,
                        quantity=key,
                        max_difference=max(diff),
                        worst_h=grid[int(np.argmax(diff))],
                        endpoint_difference=diff[-1],
                    )
                )
        last = rows[-1]
        print(
            name,
            round(last["growth_h"], 6),
            round(last["energy_charge"], 5),
            round(last["fraction_His"], 5),
            round(last["pyruvate_fmol"], 6),
            flush=True,
        )
    write(folder / "trajectories.csv.gz", profiles)
    write(folder / "endpoints.csv", summaries)
    write(folder / "balances.csv", limits)
    write(folder / "stock_snapshots.csv.gz", inventory)
    write_json(folder / "scenarios.json", settings)
    if stability:
        write(folder / "convergence.csv", stability)


def paired_pulses(config, folder):
    """Which additional effects cost predictive accuracy on the spent pulse?"""
    observations = assays()
    profile = load_profile()
    measurements, stats, comparison = [], [], []
    for i, dose in enumerate(DOSES):
        initial = tuple(profile.starts[dose])
        if not np.allclose(initial, observations.initial[i], rtol=1e-8):
            raise ValueError("Use the same initial state across model variants")
        well = replace(config.well, base_nm=dose, nucleoside_nm=0.0)
        regular = replace(config, well=well, start_fractions=initial)
        modes = {
            "quasi_buffered": replace(
                regular, well=replace(well, initial_cells=1.0), kinetics=s.Salvage(trna_loss_h=0.0)
            ),
            "finite": replace(regular, kinetics=s.Salvage(trna_loss_h=0.0)),
            "renewal": replace(regular, kinetics=s.Salvage()),
            "finite_export": regular,
        }
        for name, setup in modes.items():
            cell = Cell(setup)
            pred = cell.integrate(TIMES).rows()
            for j, species in enumerate(LABELS):
                target = observations.measured[i, j]
                modeled = np.array([r["fraction_" + species] for r in pred])
                stats.append(
                    dict(
                        scenario=name,
                        dose_nM=dose,
                        form=species,
                        **trajectory(TIMES, target, modeled),
                    )
                )
                for k, r in enumerate(pred):
                    measurements.append(
                        dict(
                            scenario=name,
                            dose_nM=dose,
                            form=species,
                            time_h=r["time_h"],
                            observed=target[k],
                            predicted=modeled[k],
                            residual=modeled[k] - target[k],
                            free_q_uM=r["q_uM"],
                            medium_q_nM=r["medium_q_pmol"] / well.medium_ml,
                            legacy_u=r["decoder_ready_u"],
                            adjusted_u=r["adjusted_ready_u"],
                            growth_h=r["growth_h"],
                            translation_aa_s=r["translation_aa_s"],
                        )
                    )
    for name in modes:
        for panel, labels in (
            ("S2_HN", LABELS[:2]),
            ("S2_all", LABELS[:4]),
            ("S3_plain", LABELS[4:]),
        ):
            matched = [r for r in stats if r["scenario"] == name and r["form"] in labels]
            brackets = [r["within_bracket"] for r in matched if r["within_bracket"] is not None]
            comparison.append(
                dict(
                    scenario=name,
                    group=panel,
                    curves=len(matched),
                    targets=sum(r["n"] for r in matched),
                    curve_mae=np.mean([r["mae"] for r in matched]),
                    first_crossings_both=len(brackets),
                    within_bracket=sum(brackets),
                )
            )
    write(folder / "pulse.csv", measurements)
    write(folder / "pulse_scores.csv", stats)
    write(folder / "pulse_comparison.csv", comparison)


def withdrawal(config, folder):
    """Acute glucose step and return at 530 s, initial optical ratios = 1."""
    observations = read(DATA / "adenylates/depaoli_fig2e.csv")
    t = np.array([float(r["time_after_switch_s"]) for r in observations])
    observed = np.array([float(r["mito_atp_ratio"]) for r in observations])
    group = read(DATA / "adenylates/depaoli_fig2i.csv")[0]
    traces, scores = [], []
    scenarios = {
        "previous": replace(config, metabolism=None, energy=en.EnergyParameters()),
        "no_glycogen": replace(
            config,
            metabolism=replace(config.metabolism, fed_glycogen_pg=0.0, initial_glycogen_pg=0.0),
        ),
        "uncoupled_HK": replace(config, matrix_hk=0.0),
        "local_HK": config,
        "low_glycogen": replace(
            config, metabolism=replace(config.metabolism, initial_glycogen_pg=0.17)
        ),
        "Xie_intermediates": replace(
            config, metabolism=replace(config.metabolism, g6p_mM=0.34, fbp_mM=0.46)
        ),
    }
    for name, scenario in scenarios.items():
        cell = Cell(scenario)
        run = cell.integrate(t / 3600.0, Condition(glucose_mM=0.0))
        rows = run.rows()
        atp = np.array([r["matrix_sensor"] for r in rows])
        glc = np.array([r["glucose_sensor"] for r in rows])
        matched = np.array([bool(r["cyt_glucose_ratio"]) for r in observations])
        glucose = np.array(
            [float(r["cyt_glucose_ratio"]) for r in observations if r["cyt_glucose_ratio"]]
        )
        scores.append(
            dict(
                model=name,
                **native(atp[1:], observed[1:]),
                glucose_mae=native(glc[matched], glucose)["mae"],
                measured_peak_s=t[np.argmax(observed)],
                model_peak_s=t[np.argmax(atp)],
                measured_peak=observed.max(),
                model_peak=atp.max(),
                measured_end=observed[-1],
                model_end=atp[-1],
                group_peak=float(group["peak_delta_ratio"]),
                group_minimum=float(group["minimum_delta_ratio"]),
                peak_error_vs_group=atp.max() - 1.0 - float(group["peak_delta_ratio"]),
                minimum_error_vs_group=atp.min() - 1.0 - float(group["minimum_delta_ratio"]),
            )
        )
        restored = run.continue_with((t[-1] + np.arange(5.0, 601.0, 5.0)) / 3600.0, Condition()).rows()
        for i, r in enumerate(rows + restored):
            traces.append(
                dict(
                    model=name,
                    second=r["time_h"] * 3600.0,
                    glucose_mM=r["glucose_mM"],
                    measured_atp=observed[i] if i < len(t) else None,
                    glycogen_pg=r.get("glycogen_pg"),
                    nadh_uM=r.get("nadh_uM"),
                    predicted_atp=r["matrix_sensor"],
                    measured_glucose=observations[i]["cyt_glucose_ratio"] if i < len(t) else None,
                    predicted_glucose=r["glucose_sensor"],
                    translation_aa_s=r["translation_aa_s"],
                    cyt_atp_fmol=r["cyt_atp_fmol"],
                    matrix_atp_fmol=r["matrix_atp_fmol"],
                    carbon_error_pmol=r["carbon_error_pmol"],
                    charge_error_fmol=r["energy_error_fmol"],
                )
            )
    write(folder / "withdrawal.csv", traces)
    write(folder / "withdrawal_scores.csv", scores)


def experiments(output=OUT, config=CellConfig(), refine=True):
    folder = output / "integrated"
    paired_pulses(config, folder)
    withdrawal(config, folder)
    expose(config, folder, refine=refine)


if __name__ == "__main__":
    experiments()
