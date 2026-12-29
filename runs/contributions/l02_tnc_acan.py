"""R-HSA-2424246. PMID 15296743 reports full-length TNC and TNR
crosslinking HA-aggrecan complexes by EM. Model two arms of one
TNC assembly using the existing contact units. Assume available
arms occur in pairs, sufficient calcium, accessible G3 on HAPLN1-
stabilized units and negligible link loss while bridged.

Each bridge holds two TNC sites, two ACAN, two HAPLN1 and twenty
HA repeats. At fixed HA synthesis, recruitment reduces contact sites
for beta3 and slows release of HA to STAB2. Rate lumps spatial
alignment and symmetry. Assume 1 U/T at 2 U of each input, with
10 T residence and 2/T access shared with link dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_acan import retained
from runs.contributions.l02_tenascin import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LecticanBridge(Component):
    source = __doc__
    arms: Stock = reads_amount(U)
    aggregate: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(0.125 / (U * U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(aggregate, capacity=limit * aggregate, grant=proportional)
    bridge = cycle(rate=association * arms * aggregate * aggregate,
                   per_cycle=[spend(2, arms), spend(2, aggregate), form(1, paired)], publish_extent=True)
    detach = cycle(rate=release * paired,
                   per_cycle=[spend(1, paired), form(2, arms), form(2, aggregate)], publish_extent=True)


paired = cell.stock(cytosol, "matrix_tnc_paired_acan_ha_hapln1", U)
route = LecticanBridge(arms=site, aggregate=retained, paired=paired)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {paired: 0 * U}
