"""Two donor draws connect MDM2 allocation with SFN reporter access.

O95155, PMID 21317885 supports UBE4B interaction with p53 and
HDM2 and extension of ubiquitin on p53. Take the free nuclear p53
sets already counted by l07_jup. Assume MDM2 holds one primed set
until extension, limiting reuse during a finite pulse. Compare SFN
reporter occupancy and processed p53 at matched p53 and MDM2 input.
Include primed in both MDM2 and p53 totals. Tagged, occupied and
processed each retain one p53 set equivalent.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_jup import p53
from runs.contributions.l09_arf import mdm
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class P53Extension(Component):
    source = (
        "PMID 21317885. Lump capture with initial marking, followed "
        "by a single effective chain extension. Borrow RNF38 unit "
        "transfer scale for both. Each event uses one activated donor "
        "package. Chain architecture and p53 set size unresolved."
    )
    mdm: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    e4: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    elongation = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=initiation * mdm * client * donor,
                  per_cycle=[spend(1, mdm), spend(1, client), spend(1, donor), form(1, primed)])
    extend = cycle(rate=elongation * e4 * primed * donor,
                   per_cycle=[spend(1, primed), spend(1, donor), form(1, mdm), form(1, tagged)],
                   publish_extent=True)


active = cell.stock(nucleus, "active_ube4b", U)
primed = cell.stock(nucleus, "mdm2_primed_p53", U)
tagged = cell.stock(nucleus, "ube4b_extended_p53", U)
occupied = cell.stock(nucleus, "proteasome_p53", U)
products = cell.stock(nucleus, "p53_set_peptide_equivalents", U)
transfer = P53Extension(mdm=mdm, client=p53, donor=nuclear_donor, primed=primed,
                        e4=active, tagged=tagged)
delivery = Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_p53")
processing = Process(bound=occupied, free=nuclear_slots, products=products).named("process_p53")
parts: tuple[Component, ...] = (
    transfer, delivery, processing,
    synthesis(active, 0.05 * U / T, source="Match the 0.5 U MDM2 starting scale."),
    degradation(active, 0.1 / T, source="Borrow nuclear RNF38 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, primed: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
