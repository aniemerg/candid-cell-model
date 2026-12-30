"""Single nuclear entry pulse of free KEAP1, outside assembled CRL3.

O60684, PMID 10523667 and PMC3133232 support KPNA6 recognition of
KEAP1. Assume an accessible KEAP1 dimer has one adapter opportunity
and uses the canonical beta receptor pathway. Do not import an intact
ubiquitin ligase. Compare KPNA1 cargo arrival at equal KPNB1 and
Ran-GTP with and without KPNA6-bound cargo. No new stress input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l06_parp16 import target
from runs.contributions.l08_kpna1 import complexed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class KeapImport(Component):
    source = (
        "Resolve adapter binding before receptor recruitment. Assume "
        "1 T at unit partners for binding and passage as for KPNA1. "
        "Assume negligible losses and adapter return only via CSE1L."
    )
    adapter: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * adapter * cargo,
                 per_cycle=[spend(1, adapter), move(1, cargo, pair)])
    load = cycle(rate=recruitment * beta * pair,
                 per_cycle=[spend(1, beta), move(1, pair, loaded)])
    enter = cycle(rate=entry * loaded * ran,
                  per_cycle=[move(1, ran, complexed), move(1, loaded, delivered), form(1, inside)],
                  publish_extent=True)


adapter, cargo, pair, loaded = (
    cell.stock(cytosol, name, U) for name in
    ("kpna6", "free_keap1_dimer", "kpna6_keap1", "kpnb1_kpna6_keap1")
)
inside = cell.stock(nucleus, "kpna6", U)
delivered = cell.stock(nucleus, "free_keap1_dimer", U)
route = KeapImport(adapter=adapter, cargo=cargo, pair=pair, beta=target, loaded=loaded,
                   ran=ran_gtp, complexed=complexed, inside=inside, delivered=delivered)
parts: tuple[Component, ...] = (route,)
# Pair and loaded both count toward adapter and KEAP1 dimer inventories.
start: dict[Stock, Quantity] = {s: 0 * U for s in (adapter, cargo, pair, loaded, inside, delivered)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=adapter).named("bl_l08_kpna6_adapter_access"),
    SharedDemand(pool=cargo).named("bl_l08_kpna6_cargo_access"),
)
