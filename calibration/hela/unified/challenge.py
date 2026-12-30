"""Prospective, conditional nutrient + signaling + iron challenge.

Fixed before use in the unified model. No experimental truth, fitting or
parameter selection. Begin 250,000 cells in 2 mL at 5 mM glucose and 0.5 mM
glutamine. After four hours deliver a 15 min pulse of EGF (5 ng/mL), holo-Tf
(125 nM), both or neither. Wash the ligand bath in every arm. The carbon
and queuine media remain unchanged. Follow both immediate and delayed outputs.
"""

from argparse import ArgumentParser
from dataclasses import replace
from itertools import product
from pathlib import Path

from calibration.hela.measures import write
from runs.hela.__main__ import arguments, setup


READ = (
    "time_h", "cells", "growth_h", "cyt_atp_fmol", "translation_aa_s",
    "oxygen_fmol_h", "glucose_in_fmol_h", "lactate_out_fmol_h", "intracellular_gln_mM",
    "ATF4_chains", "ASNS_chains", "asns_fmol_h", "asn_charged_fraction", "fraction_Asn",
    "erk2_activity", "JUNB_mrna", "DUSP1_mrna", "TFRC_chains", "tf_tfrc_surface_u",
    "tf_labile_iron_u", "tf_matrix_fe_s_iron_u", "tf_ferritin_iron_u", "tf_delivered_iron_pmol",
    "resp_oxygen_scale", "tf_ligand_balance_pmol", "tf_accounted_background_iron_pmol",
    "carbon_error_pmol", "energy_error_fmol",
)


def simulate():
    cell, cond, _ = setup(arguments(["pulse", "--unified", "all", "--cells", "250000", "--q-nm", "10"]))
    medium = replace(cond, glucose_mM=5., glutamine_mM=.5)
    lead = cell.integrate([0., 4.], medium)
    for egf, tf in product((0., 5.), (0., 125.)):
        pulse = lead.continue_with([4.05, 4.25], replace(medium, egf_ng_ml=egf), add_holo_nM=tf)
        chase = pulse.continue_with([4.5, 5., 8., 12., 24.], medium, wash_tf=True)
        for phase, trace in (("before", lead), ("pulse", pulse), ("chase", chase)):
            for r in trace.rows():
                yield dict(pulse_egf_ng_ml=egf, pulse_tf_nM=tf, phase=phase, **{k: r[k] for k in READ})


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path(__file__).with_suffix(".csv"))
    write(p.parse_args().output, simulate())
