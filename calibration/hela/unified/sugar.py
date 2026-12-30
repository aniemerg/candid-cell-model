"""Matched GALE and QNG1 interventions in the enabled all-cell HeLa model.

The standard starting cytosolic UDP-Gal is 30 µM, the existing model's
assumed donor value. A separate preparation starts at zero. GALE activity is
set to zero for four hours in each inhibited arm, then restored in the same
continuing culture. The remaining state and all medium inputs persist.

The entry contrast uses 250 nM free queuine or 250 nM queuosine. Each has
matched WT and QNG1 activity-zero arms. The standard sugar WT trace also
serves as the free-queuine WT trace. These are prospective interventions,
not fits to the Hung et al. preparation or measured HeLa sugar levels.
"""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path

from calibration.hela.measures import write
from runs.hela import galactose, queuine
from runs.hela.__main__ import arguments, setup


BEFORE = (0., .05, .25, 1., 4.)
AFTER = (4., 4.25, 5., 8., 12., 24.)
CONTINUOUS = (*BEFORE, *AFTER[1:])
GENES = ("GALE", "QTGAL", "QNG1")


def model(*, q_nm, Q_nm, udp_gal_um):
    cell, condition, _ = setup(arguments([
        "pulse", "--unified", "all", "--cells", "250000", "--q-nm", str(q_nm),
        "--Q-nm", str(Q_nm), "--udp-gal-um", str(udp_gal_um),
    ]))
    return cell, condition


def collect(trace, *, experiment, arm, phase, q_nm, Q_nm, udp_gal_um):
    """Keep concentrations in the source units and fluxes per reference cell.

    U = µM-equivalent in the reference cytosolic volume. Golgi concentrations
    use the model's lumen volume. The phosphorylated-glucose state is a
    G6P+F6P equivalent; the model assigns the fraction 0.0815/(0.0815+0.0716)
    to G6P (see unified.py and metabolism.Parameters).
    """
    cell = trace.cell
    volume = cell.context.cytosol_pl
    gal_transfers = tuple(row.label for row in galactose.TRANSFERS if row.donor == galactose.GAL)
    for row in trace.rows(genes=GENES):
        # Match salvage.Chemistry.rates: Tyr Q is total modified Tyr less
        # protected Tyr and galQ. QTGAL is unperturbed in every arm.
        qtgal_u = row["QTGAL_chains"] / cell.context.copies_per_u
        qtgal_rate = queuine.glycosylation(
            max(0., row["Tyr_all_uM"] - row["Tyr_protected_uM"] - row["galQ_uM"]),
            max(0., row["UDP_gal_uM"]), qtgal_u, cell.profile.glyco_h[1],
            queuine.K_ACCEPTOR[1], queuine.K_DONOR[1],
        )
        yield dict(
            experiment=experiment, arm=arm, phase=phase,
            q_nM=q_nm, Q_nM=Q_nm, initial_udp_gal_uM=udp_gal_um,
            time_h=row["time_h"], cells=row["cells"], growth_h=row["growth_h"],
            g6p_mM=row["phosphorylated_glucose_fmol"] / volume * .0815 / (.0815 + .0716),
            cyt_udp_glc_u=row["gal_cyt_udp_glc_u"],
            cyt_udp_gal_uM=row["UDP_gal_uM"],
            golgi_udp_gal_uM=row["gal_golgi_udp_gal_uM"],
            gale_net_udp_gal_u_h=row["gal_gale_udp_gal_u_h"],
            golgi_udp_gal_import_u_h=row["gal_udp_gal_import_u_h"],
            golgi_gal_transfer_u_h=sum(row[f"gal_{name}_u_h"] for name in gal_transfers),
            qtgal_transfer_u_h=qtgal_rate,
            galQ_uM=row["galQ_uM"], total_Tyr_tRNA_uM=row["Tyr_all_uM"],
            gale_chains=row["GALE_chains"], qtgal_chains=row["QTGAL_chains"],
            qng1_active_u=row["active_qng1_u"], q_uM=row["q_uM"],
            Q_uM=row["Q_uM"], Q5P_uM=row["QMP_uM"],
            QMP_from_turnover_pmol=row["QMP_from_turnover_pmol"],
        )


def simulate():
    rows, runtime = [], []

    def record(trace, label, phase):
        runtime.append(dict(run=label, phase=phase, seconds=trace.seconds,
                            rhs_calls=trace.rhs_calls, jacobians=trace.jacobians,
                            factorizations=trace.factorizations,
                            states=trace.cell.size, genes=len(trace.cell.program.genes)))

    standard, normal = model(q_nm=250., Q_nm=0., udp_gal_um=30.)
    depleted, depleted_normal = model(q_nm=250., Q_nm=0., udp_gal_um=0.)
    nucleoside, q_normal = model(q_nm=0., Q_nm=250., udp_gal_um=30.)

    standard_wt = standard.integrate(CONTINUOUS, normal)
    record(standard_wt, "standard_gale_wt", "continuous")
    rows.extend(collect(standard_wt, experiment="sugar", arm="standard_WT", phase="continuous",
                        q_nm=250., Q_nm=0., udp_gal_um=30.))
    # The same trajectory is the free-base WT comparator.
    rows.extend(collect(standard_wt, experiment="entry", arm="free_WT", phase="continuous",
                        q_nm=250., Q_nm=0., udp_gal_um=30.))

    depleted_wt = depleted.integrate(CONTINUOUS, depleted_normal)
    record(depleted_wt, "depleted_gale_wt", "continuous")
    rows.extend(collect(depleted_wt, experiment="sugar", arm="depleted_WT", phase="continuous",
                        q_nm=250., Q_nm=0., udp_gal_um=0.))

    for cell, condition, initial, label in (
        (standard, normal, 30., "standard"), (depleted, depleted_normal, 0., "depleted"),
    ):
        off = replace(condition, activity=(("GALE", 0.),))
        first = cell.integrate(BEFORE, off)
        restored = first.continue_with(AFTER, condition)
        record(first, f"{label}_gale_off", "inhibited")
        record(restored, f"{label}_gale_off", "restored")
        for trace, phase in ((first, "inhibited"), (restored, "restored")):
            rows.extend(collect(trace, experiment="sugar", arm=f"{label}_GALE_off_then_on",
                                phase=phase, q_nm=250., Q_nm=0., udp_gal_um=initial))

    for cell, condition, q, Q, label in (
        (standard, normal, 250., 0., "free"),
        (nucleoside, q_normal, 0., 250., "nucleoside"),
    ):
        for activity in (0., 1.):
            if label == "free" and activity == 1.:
                continue
            cond = replace(condition, activity=(("QNG1", activity),))
            trace = cell.integrate(CONTINUOUS, cond)
            arm = f"{label}_{'WT' if activity else 'QNG1_off'}"
            record(trace, arm, "continuous")
            rows.extend(collect(trace, experiment="entry", arm=arm, phase="continuous",
                                q_nm=q, Q_nm=Q, udp_gal_um=30.))
    return rows, runtime


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "sugar")
    args = parser.parse_args()
    rows, runtime = simulate()
    write(args.output / "trajectories.csv", rows)
    write(args.output / "runtime.csv", runtime)


if __name__ == "__main__":
    main()
