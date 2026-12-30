"""Compare the live ATF4–ASNS–NARS1 response to glutamine restriction.

Use the same 250,000-cell and 2 mL inoculum as the prospective challenge,
with 10 mM glucose throughout and 2 versus 0.15 mM starting glutamine.
The four matched arms change only glutamine and the indicated activity.
An independent 15-minute pulse of 5 ng/mL EGF branches from the fed
trajectory at four hours. Withdrawal leaves the accumulated nutrient and
cell states intact. Doses and sample times are fixed scenario choices.
"""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path

from calibration.hela.measures import write
from runs.hela.__main__ import arguments, setup


HERE = Path(__file__).resolve().parent
NITROGEN_GENES = ("ATF4", "ASNS", "NARS1")
SIGNAL_GENES = ("FOS", "JUNB", "DUSP1")
NITROGEN_TIMES = (0.0, 0.05, 0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0)
PULSE_TIMES = (4.0, 4.05, 4.15, 4.25)
CHASE_TIMES = (4.5, 5.0, 6.0, 8.0)
SIGNAL_TIMES = PULSE_TIMES + CHASE_TIMES
EGF_NG_ML = 5.0

NITROGEN_READOUTS = (
    "time_h", "cells", "growth_h", "glucose_mM", "glutamine_mM",
    "intracellular_gln_mM", "intracellular_glu_mM", "gln_in_fmol_h",
    "aspartate_fmol", "asparagine_fmol", "cyt_atp_fmol",
    "translation_aa_s", "isr_uncharged_signal", "isr_gcn2_active_u",
    "isr_eif2_phospho_u", "isr_loading", "isr_atf4_selectivity",
    "ATF4_mrna", "ATF4_ribosomes", "ATF4_chains_h", "ATF4_chains", "asns_occupancy",
    "ASNS_mrna", "ASNS_ribosomes", "ASNS_chains_h", "ASNS_chains", "ASNS_competent_u", "asns_fmol_h",
    "NARS1_competent_u", "asn_charge_fmol_h", "asn_demand_fmol_h",
    "charged_trna_asn_fmol", "asn_charged_fraction", "charging_speed_factor",
    "nuclear_rna_ASNS_arrival_copies_h",
)
SIGNAL_READOUTS = (
    "time_h", "egfr_activity", "erk2_activity", "elk1_activity",
    "FOS_mrna", "JUNB_mrna", "DUSP1_mrna",
    "FOS_mrna_synthesis_h", "JUNB_mrna_synthesis_h", "DUSP1_mrna_synthesis_h",
    "nuclear_rna_pause_release_copies_h",
)


def runtime(arm, phase, trace):
    return dict(
        arm=arm, phase=phase, genes=len(trace.cell.program.genes), states=trace.cell.size,
        observations=len(trace.times), last_sample_h=float(trace.times[-1]),
        evaluations=trace.evaluations, actual_rhs_calls=trace.rhs_calls,
        jacobians=trace.jacobians, factorizations=trace.factorizations, seconds=trace.seconds,
    )


def nitrogen_rows(arm, trace, samples):
    condition = trace.inputs.condition
    factors = dict(condition.activity)
    atf4 = factors.get("ATF4", 1.0)
    asns = factors.get("ASNS", 1.0)
    coupling = trace.cell.coupling
    nucleus = coupling.nucleus
    # NuclearRNA stores each locus's ordered stages consecutively.
    paused_index = len(nucleus.stages) * nucleus.genes.index("ASNS") + nucleus.stages.index("paused")
    for row, state in zip(samples, trace.states, strict=True):
        if row["time_h"] not in NITROGEN_TIMES:
            continue
        templates = row["ATF4_mrna"]
        yield dict(
            arm=arm, initial_glucose_mM=condition.glucose_mM,
            initial_glutamine_mM=condition.glutamine_mM,
            atf4_activity_factor=atf4, asns_activity_factor=asns,
            **{key: row[key] for key in NITROGEN_READOUTS},
            atf4_completions_per_mrna_h=row["ATF4_chains_h"] / templates if templates > 0 else None,
            asns_active_chain_equivalents_u=row["ASNS_competent_u"] * asns,
            asns_nuclear_paused_copies=float(state[coupling.rna.start + paused_index]),
            asn_q34_fraction=row["fraction_Asn"],
        )


def signal_rows(arm, samples, *, dose):
    for row in samples:
        time = row["time_h"]
        if time not in SIGNAL_TIMES:
            continue
        during_pulse = time <= PULSE_TIMES[-1]
        yield dict(
            arm=arm, phase="pulse_interval" if during_pulse else "post_pulse",
            pulse_egf_ng_ml=dose, current_egf_ng_ml=dose if during_pulse else 0.0,
            **{key: row[key] for key in SIGNAL_READOUTS},
        )


def simulate():
    cell, inoculum, _ = setup(arguments([
        "pulse", "--unified", "all", "--cells", "250000", "--volume-ml", "2", "--q-nm", "10",
    ]))
    fed = replace(inoculum, glucose_mM=10.0, glutamine_mM=2.0)
    low = replace(fed, glutamine_mM=0.15)
    challenges = (
        ("low_glutamine", low),
        ("low_glutamine_atf4_withheld", replace(low, activity=(("ATF4", 0.0),))),
        ("low_glutamine_asns_inhibited", replace(low, activity=(("ASNS", 0.0),))),
    )
    fed_times = sorted(set(NITROGEN_TIMES + SIGNAL_TIMES))
    fed_trace = cell.integrate(fed_times, fed)
    fed_samples = fed_trace.rows(genes=NITROGEN_GENES + SIGNAL_GENES)
    nitrogen = list(nitrogen_rows("fed", fed_trace, fed_samples))
    timing = [runtime("fed", "continuous", fed_trace)]
    for arm, condition in challenges:
        trace = cell.integrate(NITROGEN_TIMES, condition)
        timing.append(runtime(arm, "continuous", trace))
        nitrogen.extend(nitrogen_rows(arm, trace, trace.rows(genes=NITROGEN_GENES)))

    # Copy the actual fed state and cumulative bath history at hour four.
    # The uninterrupted fed samples also provide the EGF time control.
    start = fed_times.index(PULSE_TIMES[0])
    pulse = cell.integrate(
        PULSE_TIMES, replace(fed, egf_ng_ml=EGF_NG_ML),
        t0=PULSE_TIMES[0], start=fed_trace.states[start].copy(), history=fed_trace.inputs.history,
    )
    chase = pulse.continue_with(CHASE_TIMES, fed)
    timing.extend((runtime("fed_egf", "pulse", pulse), runtime("fed_egf", "withdrawal", chase)))
    signaling = list(signal_rows("fed_no_pulse", fed_samples, dose=0.0))
    for trace in (pulse, chase):
        signaling.extend(signal_rows("fed_egf", trace.rows(genes=SIGNAL_GENES), dose=EGF_NG_ML))
    return nitrogen, signaling, timing


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "nitrogen")
    args = parser.parse_args()
    nitrogen, signaling, timing = simulate()
    write(args.output / "nitrogen.csv", nitrogen)
    write(args.output / "signaling.csv", signaling)
    write(args.output / "runtime.csv", timing)


if __name__ == "__main__":
    main()
