"""Acute sodium transport, endosome acidification and iron delivery.

Four matched enabled all-cell cultures start with 250,000 cells, 10 nM
free queuine and 312.5 nM diferric holo-transferrin in 2 mL. The dose is
finite, with no wash or replenishment over four hours. The nominal holo
concentration corresponds to 25 µg/mL at 80 kDa, assuming fully loaded
transferrin. Each intervention changes catalytic activity from time zero
while keeping protein abundance and the starting state matched.

The U amount scale is µM equivalent in the reference cytosolic volume.
Endosomal and cytosolic iron are elemental iron. The pump and reduction
rates are per living cell, while delivered iron is cumulative per well.
These are model interventions, not measured dose-response predictions.
"""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path

from calibration.hela.measures import write
from runs.hela.__main__ import arguments, setup


# Seconds emphasize the initial transport response. Integration remains
# adaptive between these requested observation times.
TIMES_H = (0., 1/3600, 10/3600, 1/60, 5/60, 15/60, .5, 1., 2., 4.)
ARMS = (
    ("intact", "", 1.),
    ("ATP1A1_half", "ATP1A1", .5),
    ("ATP6V1A_quarter", "ATP6V1A", .25),
    ("STEAP3_off", "STEAP3", 0.),
)
READ = (
    "time_h", "cells", "growth_h", "cyt_atp_fmol",
    "alkali_na_mM", "alkali_k_mM", "alkali_na_bath_mM", "alkali_k_bath_mM",
    "alkali_pump_atp_fmol_h", "alkali_pump_na_out_fmol_h", "alkali_pump_k_in_fmol_h",
    "alkali_na_leak_in_fmol_h", "alkali_nhe_na_in_fmol_h", "alkali_system_a_na_in_fmol_h",
    "vatpase_endosomal_u", "vatpase_acidification_relative", "vatpase_atp_to_adp_fmol_h",
    "tf_holo_nM", "tf_tfrc_surface_u", "tf_bound_u", "tf_acidifying_u", "tf_ferric_u", "tf_ferrous_u",
    "tf_steap3_nadph_u_h", "tf_iron_delivery_u_h", "tf_delivered_iron_pmol",
    "tf_labile_iron_u", "tf_ferritin_iron_u", "tf_ligand_balance_pmol",
    "tf_accounted_background_iron_pmol",
)


def simulate():
    cell, normal, _ = setup(arguments([
        "culture", "--unified", "all", "--cells", "250000", "--q-nm", "10",
        "--Q-nm", "0", "--holo-nm", "312.5",
    ]))
    points, runtime = [], []
    for arm, gene, factor in ARMS:
        condition = replace(normal, activity=((gene, factor),)) if gene else normal
        trace = cell.integrate(TIMES_H, condition)
        runtime.append(dict(arm=arm, target=gene or "none", activity_factor=factor,
                            seconds=trace.seconds, rhs_calls=trace.rhs_calls,
                            jacobians=trace.jacobians, factorizations=trace.factorizations,
                            states=cell.size, genes=len(cell.program.genes)))
        for row in trace.rows(genes=()):
            points.append(dict(arm=arm, target=gene or "none", activity_factor=factor,
                               **{name: row[name] for name in READ}))
    return points, runtime


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "transport")
    args = parser.parse_args()
    points, runtime = simulate()
    write(args.output / "trajectories.csv", points)
    write(args.output / "runtime.csv", runtime)


if __name__ == "__main__":
    main()
