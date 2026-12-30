"""Find alternate simultaneous routes for actual HeLa workloads.

A positive parsimony cost can be tilted against pathways already selected
without rewarding gratuitous flow. The original cost may increase by at
most 1% relative to the actual full allocation. These are simultaneous
feasible examples. They neither modify the simulation nor exhaust the
set of possible pathways.
"""

import numpy as np

from runs.hela_gem.files import write_csv, write_json

from .genome_experiments import envelope, frozen, rates

CUT = 1.0e-7  # fmol/living cell/h
PENALTY = 20.0
ROUNDS = 8


def candidates(band, e):
    seen = np.zeros(e.gross.shape[0], dtype=bool)
    for key, v in (("selected", band.selected), ("minimum", band.optimum)):
        seen |= e.gross @ v > CUT
        yield key, v
    # Penalize the entire release column, including alternative isoforms
    # and reverse choices, without changing any native flux constraint.
    for i in range(1, ROUNDS + 1):
        cost = band.price * np.where(seen[e.reaction], PENALTY, 1.0)
        v = band.flux(cost)
        yield f"alternate_{i}", v
        active = e.gross @ v > CUT
        if not np.any(active & ~seen):
            break
        seen |= active


def rerouting(out, *, policy, interval, rtol, report):
    solver, points = frozen(out, policy)
    e = solver.genome.sites
    s = solver.genome.s
    records, stats = [], {}
    for case in ("fed", "depleted", "refed"):
        report(f"Alternative whole-network routes at {case} boundary")
        d = points[case]
        actual = rates(solver, d)
        band = envelope(solver, d, actual)
        used = np.zeros(len(s.ids), dtype=bool)
        selected = e.gross @ band.selected > CUT
        fixed = np.zeros_like(used)
        fixed[solver.genome.projected] = solver.gross_paths @ actual.paths > CUT
        detail = {}
        for key, v in candidates(band, e):
            gross = e.gross @ v
            signed = e.incidence @ v
            on = gross > CUT
            detail[key] = dict(
                active=int(on.sum()),
                previously_unseen=int(np.count_nonzero(on & ~used)),
                absent_in_selection=int(np.count_nonzero(on & ~selected)),
                price=band.price @ v,
                limit=band.caps[-1],
                **band.check(v),
            )
            for j in np.flatnonzero(on):
                records.append(
                    dict(
                        state=case,
                        route=key,
                        reaction_id=s.ids[j],
                        net_fmol_cell_h=signed[j],
                        gross_fmol_cell_h=gross[j],
                        in_selected_allocation=bool(selected[j]),
                        in_fixed_kinetic_paths=bool(fixed[j]),
                    )
                )
            used |= on
        stats[case] = dict(
            time_h=d.time_h,
            selected=int(selected.sum()),
            union=int(used.sum()),
            additional=int(np.count_nonzero(used & ~selected)),
            solutions=detail,
        )
    write_csv(out / "alternative_routes.csv", records)
    write_json(
        out / "alternative_routes.json",
        dict(
            units="Signed and gross fmol per living cell per hour of the full allocation alone.",
            threshold=CUT,
            scope="Same realized intracellular balances and products, same oxygen and albumin uptake. Whole allocation may share intermediates across jobs. Kinetic work remains fixed.",
            selection="Report the realized choice, the joint positive minimum, then multiply all positive costs of previously seen reactions by 20 in each round. Require the original cost to stay within 101% of the realized value.",
            limit="Stop at the first round without newly observed reactions or after eight rounds. A column seen only in an alternate solution was feasible here. No requirement to use it or guarantee of physiological direction follows. Missing columns remain unassessed by this search.",
            states=stats,
        ),
    )
