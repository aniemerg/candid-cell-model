"""Replay the native HeLa transferrin controls on the full shared cell.

Promchan and Natarajan (2020), doi:10.1371/journal.pone.0226298, Fig. 6–7,
measured receptor biotin or fluorescent transferrin. The pilot's native
sc03_control.py compares fresh iron entering on holo-Tf, with a 10 U lead
bath and a 1 U or zero-holo 10-minute challenge at each lead checkpoint.
Use the Fig. 7 nominal 25 µg/mL concentration (312.5 nM at an assumed
80 kDa) for the lead bath, and 31.25 nM to preserve that 10:1 modeled dose
ratio. This conversion assumes diferric loading for the modeled bath.
The experiment does not measure diferric occupancy or elemental iron.

Use the same 30-minute WT conditioning pulse before all branches as an
approximation to the pilot's common starting receptor partition. This
uses the shared cell exposure and exchange semantics. Every subsequent
challenge branches from its own unchanged intracellular state and receives
the same free-bath wash, with either the fresh dose or zero holo. Other
inputs use the shared HeLa reference medium. The wash also renews the
model's background metal and calcium baths equally in both challenge arms.
Retained iron differences represent matched whole-cell responses without
an isotope label or fitting the published fluorescence data. The native
entry-linked iron endpoint is comparable to modeled elemental Fe entering
on holo-Tf. Cytosolic delivery through DMT1 is a separate endpoint, after
acidification, release, and STEAP3-dependent reduction.
"""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path

import numpy as np

from calibration.hela.measures import write
from runs.hela.__main__ import arguments, setup
from runs.hela.cell import Cell, Trace


HERE = Path(__file__).resolve().parent
DOI = "10.1371/journal.pone.0226298"
LEAD_NM, PULSE_NM = 312.5, 31.25
PREP_MIN, PULSE_MIN = 30., 10.
LEAD_GRID_MIN = (0, 1, 2, 5, 10, 15, 20, 30, 40, 60)
GENES = ("TFRC", "LZTFL1", "STEAP3", "SLC11A2", "FTH1", "FTL", "SLC25A28", "SLC25A37")
# Entry-revision KO effective rate in the independent frozen pilot, 1/min.
# The WT and sorting rates are already embedded in runs.hela.transferrin.
ALTERED_ENTRY_H = 60 * 0.08919018679361077
# Independent native sc03-controls.csv, 30-min checkpoint, modeled Fe-load
# equivalents per starting receptor U. Retain as the original scenario's
# context. Only within-pilot ratios can be compared with HeLa elemental Fe.
NATIVE_30_LOAD_U = {"intact": 0.12280875716219855, "off": 0.07910786535555649,
                    "entry": 0.0513398232352099}

FATES = {
    "surface_bound_iron_pmol": ("tf_bound_u", 2.),
    "acidifying_ligand_iron_pmol": ("tf_acidifying_u", 2.),
    "endosomal_ferric_iron_pmol": ("tf_ferric_u", 1.),
    "endosomal_ferrous_iron_pmol": ("tf_ferrous_u", 1.),
    "cyt_labile_iron_pmol": ("tf_labile_iron_u", 1.),
    "ferritin_iron_pmol": ("tf_ferritin_iron_u", 1.),
    "matrix_labile_iron_pmol": ("tf_matrix_labile_iron_u", 1.),
    "matrix_fe_s_iron_pmol": ("tf_matrix_fe_s_iron_u", 1.),
    "matrix_heme_iron_pmol": ("tf_matrix_heme_iron_u", 1.),
}
STOCKS_CARRIED = tuple(key for key, _ in FATES.values()) + (
    "tf_immature_u", "tf_sorting_u", "tf_waiting_u", "tf_adaptor_loaded_u", "tf_tfrc_total_u",
)
THROUGHPUT_CARRIED = ("tf_entered_iron_pmol", "tf_delivered_iron_pmol")
READ = (
    "time_h", "cells", "growth_h", "cyt_atp_fmol", "oxygen_fmol_h", "resp_oxygen_scale",
    "tf_holo_nM", "tf_holo_pmol", "tf_apo_pmol", "tf_holo_added_pmol", "tf_holo_washed_pmol", "tf_apo_washed_pmol",
    "tf_cell_ligand_u", "tf_lost_ligand_pmol", "tf_ligand_balance_pmol", "tf_accounted_background_iron_pmol",
    "tf_tfrc_free_u", "tf_bound_u", "tf_tfrc_surface_u", "tf_tfrc_total_u", "tf_immature_u", "tf_sorting_u",
    "tf_waiting_u", "tf_adaptor_loaded_u", "tf_lztfl1_free_u", "tf_tfrc_matured_u_h", "tf_rapid_return_u_h",
    "tf_acidifying_u", "tf_ferric_u", "tf_ferrous_u", "tf_steap3_nadph_u_h",
    "tf_labile_iron_u", "tf_ferritin_iron_u", "tf_matrix_labile_iron_u", "tf_matrix_fe_s_iron_u", "tf_matrix_heme_iron_u",
    "tf_entered_iron_pmol", "tf_delivered_iron_pmol", "tf_lost_iron_pmol", "tf_iron_delivery_u_h", "tf_iron_storage_u_h",
    "tf_matrix_import_u_h", "tf_matrix_fe_s_loading_u_h", "tf_matrix_heme_loading_u_h", "tf_matrix_iron_recovered_u_h",
    "tf_background_iron_pmol", "tf_background_iron_exchange_pmol", "tf_background_iron_in_u_h",
    "endocytosis_tfrc_u_h", "endocytosis_capacity_u_h", "endocytosis_cargo_equivalents_per_vesicle",
    "endocytosis_atp_fmol_h", "endocytosis_gtp_fmol_h",
    "carbon_error_pmol", "energy_error_fmol",
    *(g + suffix for g in GENES for suffix in ("_chains", "_chains_h")),
)


def _branch(trace, sample=-1, *, cell=None):
    """An observed state is a continuation point on the same well clock."""
    sample %= len(trace.times)
    return replace(trace, cell=trace.cell if cell is None else cell,
                   times=trace.times[sample:sample + 1], states=trace.states[sample:sample + 1],
                   evaluations=0, rhs_calls=0, jacobians=0, factorizations=0, seconds=0.)


def _stats(segment, parent, mode, phase, checkpoint, trace, start_h, rtol):
    return dict(segment=segment, parent=parent, mode=mode, phase=phase, checkpoint_min=checkpoint,
                start_h=start_h, end_h=float(trace.times[-1]), duration_h=float(trace.times[-1] - start_h),
                samples=len(trace.times), method="BDF", rtol=rtol,
                evaluations=trace.evaluations, rhs_calls=trace.rhs_calls, jacobians=trace.jacobians,
                factorizations=trace.factorizations, seconds=trace.seconds)


def _readout(row, context, reference):
    pmol_per_u = context.pmol_per_well(1., row["cells"])
    fates = {key: row[stock] * per_u * pmol_per_u for key, (stock, per_u) in FATES.items()}
    return dict(**{key: row[key] for key in READ}, **fates, cell_iron_pmol=sum(fates.values()),
                cell_ligand_pmol=row["tf_cell_ligand_u"] * pmol_per_u,
                ligand_ledger_error_pmol=row["tf_ligand_balance_pmol"] - reference["tf_ligand_balance_pmol"],
                iron_ledger_error_pmol=(row["tf_accounted_background_iron_pmol"]
                                        - reference["tf_accounted_background_iron_pmol"]))


def _sample_rows(trace, *, mode, phase, segment, checkpoint, amount_nM, clock_h, reference):
    activity = dict(trace.inputs.condition.activity)
    return [dict(mode=mode, phase=phase, segment=segment, checkpoint_min=checkpoint,
                 minutes_since_mode_switch=60 * (row["time_h"] - clock_h), added_holo_nM=amount_nM,
                 receptor_entry_h=trace.cell.config.unified.iron.entry_h,
                 lztfl1_activity=activity.get("LZTFL1", 1.),
                 **_readout(row, trace.cell.context, reference))
            for row in trace.rows(genes=GENES)]


def _pulse_summary(mode, minute, before, blank, pulsed, medium_ml):
    blank_before, blank_end = blank
    pulse_before, pulse_end = pulsed
    blank_entry = blank_end["tf_entered_iron_pmol"] - blank_before["tf_entered_iron_pmol"]
    pulse_entry = pulse_end["tf_entered_iron_pmol"] - pulse_before["tf_entered_iron_pmol"]
    blank_delivery = blank_end["tf_delivered_iron_pmol"] - blank_before["tf_delivered_iron_pmol"]
    pulse_delivery = pulse_end["tf_delivered_iron_pmol"] - pulse_before["tf_delivered_iron_pmol"]
    fresh_entry = pulse_entry - blank_entry
    fresh_delivery = pulse_delivery - blank_delivery
    added_fe = 2 * PULSE_NM * medium_ml
    native = NATIVE_30_LOAD_U[mode] if minute == 30 else None
    return dict(
        mode=mode, checkpoint_min=minute, pulse_min=PULSE_MIN, lead_holo_nominal_nM=LEAD_NM,
        fresh_holo_nM=PULSE_NM, fresh_holo_pmol=PULSE_NM * medium_ml, prep_min=PREP_MIN, source_doi=DOI,
        receptor_entry_h=before["receptor_entry_h"], lztfl1_activity=before["lztfl1_activity"],
        surface_free_u=before["tf_tfrc_free_u"], surface_bound_u=before["tf_bound_u"],
        surface_total_u=before["tf_tfrc_surface_u"], receptor_total_u=before["tf_tfrc_total_u"],
        lead_holo_nM=before["tf_holo_nM"], lead_entry_iron_u_h=2 * before["endocytosis_tfrc_u_h"],
        lead_dmt1_delivery_u_h=before["tf_iron_delivery_u_h"],
        pulse_endocytosed_iron_pmol=pulse_entry, blank_endocytosed_iron_pmol=blank_entry,
        pulse_delivered_iron_pmol=pulse_delivery, blank_delivered_iron_pmol=blank_delivery,
        fresh_endocytosed_iron_pmol=fresh_entry, fresh_delivered_iron_pmol=fresh_delivery,
        fresh_endocytosis_pmol_h=fresh_entry * 60 / PULSE_MIN, fresh_delivery_pmol_h=fresh_delivery * 60 / PULSE_MIN,
        fresh_endocytosed_fraction_of_added_iron=fresh_entry / added_fe,
        fresh_delivered_fraction_of_added_iron=fresh_delivery / added_fe,
        fold_fresh_endocytosed_vs_intact=None, fold_fresh_delivered_vs_intact=None,
        fold_surface_free_vs_intact=None, fold_surface_total_vs_intact=None,
        native_fresh_entry_load_u=native, native_fresh_entry_fold_vs_intact=(
            native / NATIVE_30_LOAD_U["intact"] if native else None
        ),
        **{f"fresh_retained_{fate}": pulse_end[fate] - blank_end[fate] for fate in FATES},
        fresh_retained_cell_iron_pmol=pulse_end["cell_iron_pmol"] - blank_end["cell_iron_pmol"],
        fresh_cell_associated_ligand_pmol=pulse_end["cell_ligand_pmol"] - blank_end["cell_ligand_pmol"],
        fresh_apo_pmol=pulse_end["tf_apo_pmol"] - blank_end["tf_apo_pmol"],
        fresh_lost_iron_pmol=pulse_end["tf_lost_iron_pmol"] - blank_end["tf_lost_iron_pmol"],
        fresh_steap3_nadph_at_pulse_end_u_h=pulse_end["tf_steap3_nadph_u_h"] - blank_end["tf_steap3_nadph_u_h"],
        fresh_background_entry_pmol=(blank_end["tf_background_iron_pmol"] - pulse_end["tf_background_iron_pmol"]
                                     + pulse_end["tf_background_iron_exchange_pmol"]
                                     - blank_end["tf_background_iron_exchange_pmol"]),
        wash_carry_error_u=max(abs(at_start[key] - before[key]) for at_start in (blank_before, pulse_before)
                               for key in STOCKS_CARRIED),
        wash_throughput_carry_error_pmol=max(abs(at_start[key] - before[key])
                                            for at_start in (blank_before, pulse_before) for key in THROUGHPUT_CARRIED),
        max_iron_ledger_error_pmol=max(abs(row["iron_ledger_error_pmol"]) for row in (*blank, *pulsed)),
        max_ligand_ledger_error_pmol=max(abs(row["ligand_ledger_error_pmol"]) for row in (*blank, *pulsed)),
    )


def simulate(times=LEAD_GRID_MIN, *, rtol=2e-7):
    wanted = set(times)
    if not wanted or wanted - set(LEAD_GRID_MIN):
        raise ValueError("Choose at least one native checkpoint")
    if not np.isfinite(rtol) or rtol <= 0.:
        raise ValueError("Use a finite positive relative tolerance")
    cell, normal, _ = setup(arguments(["pulse", "--unified", "all", "--cells", "250000", "--q-nm", "10"]))
    bundle = cell.config.unified
    altered = Cell(replace(cell.config, unified=replace(bundle, iron=replace(bundle.iron, entry_h=ALTERED_ENTRY_H))))
    if altered.size != cell.size or altered.program.names != cell.program.names:
        raise ValueError("Entry intervention must preserve the full-cell state layout")
    # Cell normally calibrates cargo equivalents per vesicle to its entry
    # rate. Keep the same frozen WT service here so the entry intervention
    # changes only transport requests, including their actual vesicle cost.
    altered.coupling.endocytosis = cell.coupling.endocytosis
    off = replace(normal, activity=(("LZTFL1", 0.),))
    modes = (("intact", cell, normal), ("off", cell, off), ("entry", altered, off))

    seed = Trace(cell, np.array([0.]), cell.start[None, :], cell.controls(normal), evaluations=0)
    clock = PREP_MIN / 60.
    prep = seed.continue_with([0., clock], normal, wash_tf=True, add_holo_nM=LEAD_NM, rtol=rtol)
    reference = prep.cell.observe(float(prep.times[0]), prep.states[0], prep.inputs, genes=GENES)
    trajectories = _sample_rows(prep, mode="shared", phase="preparation", segment="prep", checkpoint=None,
                                amount_nM=LEAD_NM, clock_h=clock, reference=reference)
    stats = [_stats("prep", "", "shared", "preparation", None, prep, 0., rtol)]
    pulses = []
    lead_grid = clock + np.array(LEAD_GRID_MIN) / 60.
    for mode, branch_cell, condition in modes:
        lead_id = f"{mode}_lead"
        lead = _branch(prep, cell=branch_cell).continue_with(lead_grid, condition, rtol=rtol)
        stats.append(_stats(lead_id, "prep", mode, "lead", None, lead, clock, rtol))
        rows = _sample_rows(lead, mode=mode, phase="lead", segment=lead_id, checkpoint=None,
                            amount_nM=0., clock_h=clock, reference=reference)
        trajectories.extend(rows)
        for index, minute in enumerate(LEAD_GRID_MIN):
            if minute not in wanted:
                continue
            start = float(lead.times[index])
            checkpoint = _branch(lead, index)
            matched = []
            for phase, dose in (("blank", 0.), ("fresh", PULSE_NM)):
                segment = f"{mode}_{minute}_{phase}"
                pulse = checkpoint.continue_with([start, start + PULSE_MIN / 60.], condition,
                                                 wash_tf=True, add_holo_nM=dose, rtol=rtol)
                stats.append(_stats(segment, lead_id, mode, phase, minute, pulse, start, rtol))
                branch_rows = _sample_rows(pulse, mode=mode, phase=phase, segment=segment, checkpoint=minute,
                                           amount_nM=dose, clock_h=clock, reference=reference)
                matched.append(branch_rows)
                trajectories.extend(branch_rows)
            pulses.append(_pulse_summary(mode, minute, rows[index], *matched, cell.well.medium_ml))

    intact = {row["checkpoint_min"]: row for row in pulses if row["mode"] == "intact"}
    for row in pulses:
        ref = intact[row["checkpoint_min"]]
        for source, target in (("fresh_endocytosed_iron_pmol", "fold_fresh_endocytosed_vs_intact"),
                               ("fresh_delivered_iron_pmol", "fold_fresh_delivered_vs_intact"),
                               ("surface_free_u", "fold_surface_free_vs_intact"),
                               ("surface_total_u", "fold_surface_total_vs_intact")):
            row[target] = row[source] / ref[source] if ref[source] > 0. else None
    return trajectories, pulses, stats


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    parser.add_argument("--times", type=int, choices=LEAD_GRID_MIN, nargs="+", default=LEAD_GRID_MIN,
                        help="Checkpoint minutes for fresh and blank pulses, with the full lead grid retained")
    parser.add_argument("--rtol", type=float, default=2e-7)
    args = parser.parse_args()
    trajectories, pulses, stats = simulate(args.times, rtol=args.rtol)
    write(args.output / "iron_trajectories.csv", trajectories)
    write(args.output / "iron_pulses.csv", pulses)
    write(args.output / "iron_solver.csv", stats)


if __name__ == "__main__":
    main()
