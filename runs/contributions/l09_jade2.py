"""Q9NQC1, PMID 25018020. JADE2-dependent LSD1 destabilization
was observed in neural differentiation models. Resolve a conditional
exchangeable fraction of each existing assembly. A free JADE2 can
act as ligase and a released KDM1A can be tagged. No inference that
intact HBO1 catalyzes transfer or that CoREST must release its client.
Compare K4 demethylation and K12 acetylation at matched dissociation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_corest import corest
from runs.contributions.l07_h4 import hbo1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Tagging, nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


class SubunitExchange(Component):
    source = (
        "One releasable subunit per competent complex. Assume a closed "
        "free cohort with rapid rebinding in 1 T at unit partners. "
        "Default to intact complexes. Compare 0.5/T release in the "
        "exchangeable context. Original modules own supply and loss."
    )
    intact: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    release = parameter(0 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=release * intact,
                  per_cycle=[move(1, intact, remainder), form(1, subunit)])
    rejoin = cycle(rate=binding * remainder * subunit,
                   per_cycle=[move(1, remainder, intact), spend(1, subunit)])


jade2 = cell.stock(nucleus, "free_jade2", U)
writer = cell.stock(nucleus, "hbo1_without_jade2", U)
lsd1 = cell.stock(nucleus, "released_kdm1a_fad", U)
eraser = cell.stock(nucleus, "corest_without_kdm1a", U)
tagged = cell.stock(nucleus, "tagged_kdm1a", U)
busy = cell.stock(nucleus, "proteasome_kdm1a", U)
products = cell.stock(nucleus, "kdm1a_peptide_equivalents", U)
activation = SubunitExchange(intact=hbo1, subunit=jade2, remainder=writer).named("jade2_release")
exposure = SubunitExchange(intact=corest, subunit=lsd1, remainder=eraser).named("lsd1_release")
# One charged package per committed client on the SPOP scale. Keep
# FAD with the KDM1A equivalents through degradation for this pulse.
tag = Tagging(ligase=jade2, client=lsd1, donor=nuclear_donor, tagged=tagged).named("tag_lsd1")
parts: tuple[Component, ...] = (
    activation, exposure, tag,
    Access(pool=hbo1).named("jade2_writer_access"), Access(pool=corest).named("lsd1_corest_access"),
    Access(pool=lsd1).named("released_lsd1_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_lsd1"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_lsd1"),
)
# Writer remainder equals free JADE2. Eraser remainder counts released,
# tagged, busy and processed KDM1A. Occupied also holds one nuclear slot.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (jade2, writer, lsd1, eraser, tagged, busy, products)
}
