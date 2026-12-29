"""R-HSA-141409. MAD1 binds the kinetochore, and in this cell the MAD1
it binds with comes off the nuclear pore basket.

Two checkpoint platforms already exist here and were unconnected.
l08_zc3hc1 builds the interphase one: TPR and ZC3HC1 interlink the pore
basket, MAD1:MAD2 docks on it, and the docked platform converts open
MAD2 with CDC20. l08_mad1l1 holds the mitotic one, active MAD1 with
closed MAD2 at the kinetochore, which does the same conversion against
the KMN network, and it says in its own words that its templates are
supplied only as a mitotic pulse, with an effective supply left at zero.
This module supplies them from the basket instead, which is where that
cohort is known to sit before mitosis.

Which free partner becomes limiting, and who sees it. The docked basket
platform. It is the pool the interphase conversion in l08_zc3hc1 reads,
so every unit that leaves for a kinetochore is a unit that pool no
longer has, and the basket checkpoint weakens exactly as the kinetochore
one is armed. Its own detachment back to the basket-competent state
spends the same pool, so with this relocation there are two draws on it
and it now carries one ceiling, added with its declaration in
l08_zc3hc1.

Conditional on mitosis and on kinetochores being there. The rate reads
the mitotic flag of l07_mis18, the same gate the condensin contact and
l05b_rb1_condensin use, so there is no relocation in interphase, and it
scales with the RZZ-docked kinetochores of l01_rzz, read through the
vacant Spindly slot pool of l01_spdl1 without consuming it: with no
assembled RZZ at kinetochores there is nowhere to go. The receptor
itself is not resolved, since BUB1 and the RZZ complex both contribute
and neither is counted here, so the docked kinetochore enters as an
availability term rather than as a site that is occupied.

Compartments, stated. The basket pool is indexed in the nucleus and the
kinetochore template in cytosol, as each owner has it. The transfer
across that boundary stands for nuclear envelope breakdown, which this
cell does not model as an event; the index change is bookkeeping, not
transport, and one platform leaves the basket for each template formed,
so the cohort is conserved across the move.

Assumed. The rate. No measured figure for the relocation was found, so
1/(U U T) at unit mitotic flag, unit platform and unit docked
kinetochore is borrowed from the house encounter scale used for the
other mitotic contacts here, and the move is one-way: the return of
MAD1 to the basket at mitotic exit is not modeled, and the template's
own loss in l08_mad1l1 is what removes it. Illustrative in both
directions.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_spdl1 import empty as docked_kinetochore
from runs.contributions.l07_mis18 import renewal
from runs.contributions.l08_mad1l1 import template
from runs.contributions.l08_zc3hc1 import docked


class KinetochoreRelocation(Component):
    source = (
        "R-HSA-141409 with PMID 11181178: MAD1 binds unattached "
        "kinetochores, where it holds closed MAD2 and templates the "
        "checkpoint. Assumed: that the pore-basket MAD1:MAD2 cohort of "
        "l08_zc3hc1 is the source, which is the only MAD1:MAD2 platform "
        "this cell holds before mitosis; a 1/(U U T) relocation at unit "
        "mitotic flag, platform and docked kinetochore, borrowed from the "
        "house mitotic contact scale; one template per platform moved; "
        "and no return at mitotic exit. The docked kinetochore is read, "
        "not consumed, so no site is occupied and the BUB1 and RZZ "
        "receptors are left unresolved inside that term."
    )
    basket: Stock = reads_amount(U)
    kinetochore: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    relocation = parameter(1 / (U * U * T), nonnegative=True)
    move_platform = flow(
        source=basket, target=sites,
        rate=renewal.mitotic * relocation * basket * kinetochore,
        publish_total=True,
    )


# Nothing is declared here. The basket platform keeps its owner
# (l08_zc3hc1), the kinetochore template l08_mad1l1 with its own supply
# and loss, and the docked kinetochore pool l01_spdl1, which is only
# read. The basket platform is spent both by the detachment there and by
# this relocation, so its owner's file now carries one policy for it.
parts: tuple[Component, ...] = (
    KinetochoreRelocation(basket=docked, kinetochore=docked_kinetochore, sites=template,
                          ).named("l05b_mad1_basket_to_kinetochore"),
)
# Quiet unless the mitotic flag is raised and both pools are supplied.
# With them, compare docked kinetochores high or low: the open MAD2
# conversion moves from the basket route of l08_zc3hc1 to the kinetochore
# route of l08_mad1l1 without changing the amount of MAD1:MAD2 in the
# cell, which is the point of the relocation.
start: dict[Stock, Quantity] = {}
