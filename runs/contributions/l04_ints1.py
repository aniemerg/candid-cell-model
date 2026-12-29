"""PMC10866050 Fig 3B, human Integrator architecture. INTS5:INTS8
contacts INTS1 and INTS2 in the INTS1:INTS2:INTS7 backbone. Assume
a single scaffold forms before either snRNA or PP2A engagement.
The mobile scaffold contains neither INTS11 nor PP2A until recruited.

Compare limiting backbone at equal shoulder for U2 readthrough and
PP2A capture. Each scaffold carries one backbone and one shoulder,
including the U1, U2 and INTS6-associated states. Totals are closed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class IntegratorScaffold(Component):
    source = "Assume 1 T unit docking and 10 T residence on the Integrator lifetime scale."
    backbone: Stock = reads_amount(U)
    shoulder: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=capture * shoulder * backbone,
                 per_cycle=[move(1, shoulder, scaffold), spend(1, backbone)], publish_extent=True)
    split = cycle(rate=release * scaffold,
                  per_cycle=[move(1, scaffold, shoulder), form(1, backbone)])


backbone = cell.stock(nucleus, "ints1_ints2_ints7", U)
shoulder = cell.stock(nucleus, "ints5_ints8_module", U)
scaffold = cell.stock(nucleus, "integrator_backbone_shoulder", U)
parts: tuple[Component, ...] = (
    IntegratorScaffold(backbone=backbone, shoulder=shoulder, scaffold=scaffold),
    # The scaffold is drawn by its own split, by INTS11 docking in
    # l04_ints11 and by the double-mark contact of l04b_cdk7_ser7, so its
    # one policy sits here with the declaration.
    Access(pool=scaffold).named("integrator_scaffold_access"),
)
start: dict[Stock, Quantity] = {backbone: 0 * U, shoulder: 0 * U, scaffold: 1 * U}


# PMID 33548203. Resolve one INTS5 and INTS8 in each shoulder.
# Match scaffold unit encounter and 10 T residence. Compare replacing
# assembled input with equal backbone and limiting INTS8 for snRNA
# processing and PP2A occupancy. Only free shoulder dissociates.
ints5 = cell.stock(nucleus, "free_ints5", U)
ints8 = cell.stock(nucleus, "free_ints8", U)
parts += (
    Access(pool=shoulder).named("free_ints58_access"),
    CapPartner(cap=ints5, partner=ints8, occupied=shoulder,
               association=1 / (U * T), dissociation=0.1 / T).named("ints58_pair"),
)
start.update({ints5: 0 * U, ints8: 0 * U})
