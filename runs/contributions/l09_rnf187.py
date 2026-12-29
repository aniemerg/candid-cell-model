"""Q5TA31. PMID 20852630 links K48 self-tagging to RACO-1 loss.
PMID 23624934 shows nuclear dimers bind c-Jun and both partners
need methylation for efficient dimerization. Follow pre-methylated
monomers without stabilizing K63 input. Limit self-tagging to free
monomers as a replaceable approximation, without resolving cis/trans.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_cop1 import client
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class RacoPartition(Component):
    source = (
        "Assume one c-Jun per dimer, unavailable to COP1 while bound. "
        "Borrow COP1 encounter and release scales for dimer formation "
        "and binding. Assume one nuclear E2 package per self-tagged "
        "monomer with transfer competing equally at unit amounts."
    )
    single: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    jun: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=encounter * single * single, per_cycle=[spend(2, single), form(1, pair)])
    split = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(2, single)])
    capture = cycle(rate=encounter * pair * jun, per_cycle=[spend(1, jun), move(1, pair, bound)])
    release = cycle(rate=off * bound, per_cycle=[form(1, jun), move(1, bound, pair)])
    commit = cycle(rate=transfer * single * donor, per_cycle=[spend(1, donor), move(1, single, tagged)])


single, pair, bound, tagged, busy, products = (
    cell.stock(nucleus, "rnf187_" + state, U)
    for state in ("methylated", "dimer", "dimer_jun", "k48", "engaged", "peptides")
)
parts: tuple[Component, ...] = (
    RacoPartition(single=single, pair=pair, jun=client, bound=bound, donor=nuclear_donor, tagged=tagged),
    Access(pool=single).named("raco_monomer_access"),
    Access(pool=pair).named("raco_dimer_access"),
    Access(pool=client).named("accessible_c_jun_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_rnf187"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_rnf187"),
    synthesis(single, 0 * U / T, source="Optional pulse, loss through self-tagging only."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (single, pair, bound, tagged, busy, products)}
