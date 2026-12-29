"""DACT1 holds free DVL2 and passes it to the lysosome.

Reactome R-HSA-4641147 (release 99, cytosol): DACT1 (Dapper 1,
Q9NYF0) binds DVL2 (O14641). PMID 11970895 (Xenopus embryos and
cultured cells): Dapper associates with Dishevelled and antagonizes
its signaling. PMID 16446366 (cultured mammalian cells): Dapper 1
binds DVL2 and lowers its amount by a route that lysosome inhibitors
block and proteasome inhibitors do not. No rate is reported.

The cell had free DVL2 with many users and no DACT1. Declare an
optional DACT1 pool. It docks one free DVL2 of l06_dvl2, reversibly.
The docked pair is delivered to the lysosome through one
fusion-ready slot of l09_reformation. DACT1 is assumed to return
from delivery, since its own loss with DVL2 is not reported. That
makes it a reusable adaptor and DVL2 the partner that runs out.
Luminal digestion is not resolved, so the delivered stock is terminal.

Which partner limits: at low DACT1 the adaptor is the bottleneck
and its return sets the pace. Once DVL2 falls, DVL2 limits. Every
reader of free DVL2 sees the change: FZD6 and RYK complexes,
PIP5K1B pairing, DIXDC1 contacts, KLHL12 capture for the proteasome
and RNF41 K63 tagging. Undocking is the reuse route against
delivery. This lysosomal loss is separate from the KLHL12 route.
Silent without the optional DACT1 pulse and DVL2.

Compare FZD6:DVL2, PIP5K1B pairing and KLHL12-tagged DVL2 at equal
DVL2 across DACT1 pulses. Count DVL2 and DACT1 in the docked stock
and DVL2 in the delivered stock. Hepatocyte DVL2, 1.14e4 copies
(PMID 35579278 EV2 Tab3 row 2098), is not mapped to U.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_dvl2 import free as dvl2
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_reformation import ready, spent
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DapperDishevelledDisposal(Component):
    source = (
        "R-HSA-4641147, PMID 16446366. Assumed one DACT1 per DVL2, "
        "1/(U T) docking and 2 T residence as for other DVL2 "
        "contacts, and 1/(U T) delivery per fusion-ready slot as for "
        "ITCH-sorted cargo in l09_arrdc1. Return of DACT1 at "
        "delivery is an assumption."
    )
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * adaptor * client,
                 per_cycle=[spend(1, adaptor), spend(1, client), form(1, docked)])
    leave = cycle(rate=escape * docked,
                  per_cycle=[spend(1, docked), form(1, adaptor), form(1, client)])
    deliver = cycle(rate=transit * docked * ready,
                    per_cycle=[spend(1, docked), form(1, adaptor), form(1, delivered),
                               move(1, ready, spent)], publish_extent=True)


dact1 = cell.stock(cytosol, "available_dact1", U)
docked = cell.stock(cytosol, "dact1_dvl2", U)
delivered = cell.stock(lysosome, "dact1_delivered_dvl2", U)
parts: tuple[Component, ...] = (
    synthesis(dact1, 0 * U / T, source="Optional DACT1 input. No Translation makes it yet."),
    degradation(dact1, 0.1 / T, source="Assume 10 T free lifetime, protected while docked."),
    Access(pool=dact1).named("l09_available_dact1_access"),
    DapperDishevelledDisposal(adaptor=dact1, client=dvl2, docked=docked, ready=ready,
                              spent=spent, delivered=delivered).named("l09_dact1_dvl2_disposal"),
)
start: dict[Stock, Quantity] = {dact1: 0 * U, docked: 0 * U, delivered: 0 * U}
