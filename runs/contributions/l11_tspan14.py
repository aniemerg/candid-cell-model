"""Use the Jagged-only pulse of l01_jag1. At matched ADAM10 and
TSPAN15 vary TSPAN14. Compare CDH2 shedding and NOTCH1 stub production.
Count both tetraspanin contacts in ADAM10 totals. Each cut leaves
the ectodomain with the apposed ligand and releases a membrane stub.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_jag1 import adam10, engaged, exported, stub
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NotchAllocation(Component):
    source = (
        "Q8NG11 PMID 23091066 human TSPAN14 interacts with ADAM10 "
        "and promotes ligand-dependent NOTCH1 signaling. Select a "
        "surface exchange approximation after ER exit. Assume 1:1 "
        "partition as for TSPAN15, unit association and 2 T dwell. "
        "Use JAG1 contact as the eligible substrate with unchanged "
        "unit S2 rate. Bound enzyme protected and unavailable for "
        "other clients, no intrinsic rate enhancement inferred. "
        "l05_mir449 supplies ADAM10. Water buffered."
    )
    free: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * free * protease, per_cycle=[move(1, free, pair), spend(1, protease)])
    leave = cycle(rate=off * pair, per_cycle=[move(1, pair, free), form(1, protease)])
    cut = cycle(rate=cleavage * pair * occupied,
                per_cycle=[move(1, occupied, neighbor), form(1, remaining)], publish_extent=True)


free = cell.stock(cytosol, "surface_tspan14", U)
bound = cell.stock(cytosol, "surface_tspan14_adam10", U)
parts: tuple[Component, ...] = (
    NotchAllocation(free=free, protease=adam10, pair=bound, occupied=engaged,
                    neighbor=exported, remaining=stub),
    Access(pool=free).named("tspan14_access"),
    synthesis(free, 0 * U / T, source="Optional mature TSPAN14 cohort."),
    degradation(free, 0.05 / T, source="Borrow TSPAN15 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
