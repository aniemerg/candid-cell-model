"""Compare expression allocation, chemistry and optional interventions.

The first three arms use identical media and free queuine, with no added
EGF or transferrin. The final two arms compare optional stimuli and the
selectable QTRT delivery/RNA route. Only the physical cell is integrated.
"""

from argparse import ArgumentParser
from pathlib import Path

from calibration.hela.measures import write
from runs.hela.__main__ import setup, arguments


HERE = Path(__file__).resolve().parent
ALL = ["--unified", "all"]
ARMS = {
    "earlier": ["--shared"],
    "allocation": [*ALL, "--allocation-only"],
    "enabled": ALL,
    "delayed": [*ALL, "--qtrt-delivery", "boundless", "--qtrt-rna", "processed"],
    "stimulated": [*ALL, "--holo-nm", "312.5", "--egf-ng-ml", "10"],
}
COMMON = """
time_h cells growth_h protein_pg ribosomes free_ribosomes engaged_ribosomes translation_aa_s
formed_residues glucose_mM glucose_in_fmol_h lactate_out_fmol_h oxygen_fmol_h
intracellular_gln_mM gln_in_fmol_h cyt_atp_fmol redox_ratio shuttle_nadh_fmol_h ast_glu_fmol_h
fraction_Asn fraction_Tyr UDP_gal_uM galQ_uM tgt_u glucose_net_pmol
""".split()
EXTRA = """
guan_gtp_mM uridine_utp_mM charging_total_fmol_h asns_fmol_h asn_charged_fraction
ASNS_chains NARS1_chains ATF4_chains GALE_chains gal_gale_udp_gal_u_h
TFRC_chains tf_labile_iron_u tf_delivered_iron_pmol resp_oxygen_scale
nuclear_rna_arrival_copies_h nuclear_pol_free_copies nuclear_transcription_drive
cap_gtp_to_cap_fmol_h cap_pause_scale erk2_activity JUNB_mrna DUSP1_mrna FOS_mrna CCND1_mrna
""".split()


def run(arm, flags):
    c, cond, _ = setup(arguments(["pulse", "--cells", "250000", "--q-nm", "10", *flags]))
    trace = c.integrate([0., .25, 1., 2., 4., 8., 12., 16., 24., 36., 48., 60., 72.], cond)
    samples = trace.rows()
    points = [dict(arm=arm, **{k: row[k] for k in COMMON}, **{k: row.get(k) for k in EXTRA})
              for row in samples]
    runtime = dict(
        arm=arm, genes=len(c.program.genes), states=c.size, evaluations=trace.evaluations,
        actual_rhs_calls=trace.rhs_calls, jacobians=trace.jacobians,
        factorizations=trace.factorizations, seconds=trace.seconds,
    )
    balances = []
    for key in samples[0]:
        if (any(s in key for s in ("_balance", "_error", "_residual"))
            or key.startswith("min_") or "_min_" in key):
            series = [row[key] for row in samples]
            balances.append(dict(arm=arm, key=key, minimum=min(series), maximum=max(series),
                                 last=series[-1], max_abs=max(map(abs, series))))
    print(arm, c.size, f"{trace.seconds:.2f}s", points[4]["fraction_Asn"],
          points[-1]["cells"], flush=True)
    return points, runtime, balances


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE / "combined")
    args = p.parse_args()
    all_points, timings, errors = [], [], []
    for arm, flags in ARMS.items():
        points, runtime, balances = run(arm, flags)
        all_points.extend(points)
        timings.append(runtime)
        errors.extend(balances)
        write(args.output / "trajectories.csv", all_points)
        write(args.output / "timing.csv", timings)
        write(args.output / "balances.csv", errors)


if __name__ == "__main__":
    main()
