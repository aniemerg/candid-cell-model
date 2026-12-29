"""Q96AY4, PMID 23036704. TTC28 associates with Aurora B
and supports midzone microtubule organization. In anaphase use
the existing tagged spindle passenger cohort as available for
association. Compare CCDC69-dependent MKLP1 phosphorylation
with variable TTC28. Both held states include one TTC28 and
one tagged passenger. Aligned retains two polymer equivalents.
No intrinsic crosslinking or kinase inhibition inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_klhl13 import spindle
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TtcContact(BAF45Binding):
    source = "Assume one TTC28 per passenger with CCDC69 1/(U T) recruitment and 2 T residence."


class MidzoneRetention(Component):
    source = (
        "Assume one local alignment site spanning two preexisting "
        "lattices and retention by the associated machinery. Use "
        "1/T capture at two U polymer and 2 T mean dwell. "
        "Require release before redistribution to CCDC69."
    )
    local: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    aligned: Stock = reads_amount(U)
    on = parameter(0.25 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=on * local * lattice * lattice,
                 per_cycle=[move(1, local, aligned), spend(2, lattice)], publish_extent=True)
    release = cycle(rate=off * aligned, per_cycle=[move(1, aligned, local), form(2, lattice)])


free, local, aligned = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_ttc28", "ttc28_tagged_aurkb", "midzone_ttc28_aurkb_pair")
)
parts: tuple[Component, ...] = (
    TtcContact(scaffold=free, partner=spindle, assembled=local),
    MidzoneRetention(local=local, lattice=polymer, aligned=aligned),
    Access(pool=spindle).named("spindle_passenger_access"),
    Access(pool=free).named("ttc28_access"),
    Access(pool=local).named("ttc28_passenger_access"),
    synthesis(free, 0 * U / T, source="Optional anaphase TTC28 pulse."),
    degradation(free, 0.05 / T, source="Assume mean free lifetime ten contact residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
