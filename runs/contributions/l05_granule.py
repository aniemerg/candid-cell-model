"""A finite G3BP1 pool can temporarily retain waiting small subunits.

R03 CPX-21432 Complex properties (ECO:0000353) describes G3BP1 contact
with 40S and CAPRIN1 association. Assume only waiting capacity participates
and its partner large subunit remains reserved. A held unit tracks contact,
not a whole granule. The one-site approximation, reversibility and rates
are synthetic. No 40S stoichiometry is inferred from the complex roster.

Q14444 and PMIDs 17210633, 27022092 support alternate G3BP1
partners CAPRIN1 and USP10. Keep the partner-free contact possible.
Translate opposing effects on condensation into a testable residence
hypothesis. Hold capture fixed and double residence with CAPRIN1,
halve it with USP10. No measured dwell times or phase transition
inferred. Count each contact once in waiting capacity, each partner
across free, paired and 40S states. Treat both partner cohorts as
stable over the short pulse without extrapolating hepatocyte lifetimes.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l05_readiness import waiting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleContact(Component):
    source = "CPX-21432 Complex properties. One effective G3BP1 site per contact."
    sites: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1.5 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(sites, capacity=ceiling * sites, grant=proportional)
    retain = cycle(
        rate=capture * sites * waiting,
        per_cycle=[spend(1, waiting), spend(1, sites), form(1, held)],
        publish_extent=True,
    )
    return_to_pool = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, sites), form(1, waiting)],
        publish_extent=True,
    )


class GranulePartner(Component):
    source = "Assume 1/T capture at unit partner and 2 T residence outside contacts."
    g3bp: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * g3bp * partner,
                 per_cycle=[spend(1, g3bp), spend(1, partner), form(1, paired)])
    release = cycle(rate=off * paired,
                    per_cycle=[spend(1, paired), form(1, g3bp), form(1, partner)])


sites = cell.stock(cytosol, "g3bp1_accessible", U)
held = cell.stock(cytosol, "g3bp1_40s_contact", U)
contact = GranuleContact(sites=sites, waiting=waiting, held=held)
caprin = cell.stock(cytosol, "free_caprin1", U)
usp10 = cell.stock(cytosol, "free_usp10", U)
cap_pair = cell.stock(cytosol, "g3bp1_caprin1", U)
usp_pair = cell.stock(cytosol, "g3bp1_usp10", U)
cap_held = cell.stock(cytosol, "g3bp1_caprin1_40s", U)
usp_held = cell.stock(cytosol, "g3bp1_usp10_40s", U)
parts: tuple[Component, ...] = (
    contact,
    GranulePartner(g3bp=sites, partner=caprin, paired=cap_pair).named("caprin_binding"),
    GranulePartner(g3bp=sites, partner=usp10, paired=usp_pair).named("usp10_binding"),
    GranuleContact(sites=cap_pair, waiting=waiting, held=cap_held,
                   release=0.125 / T).named("caprin_retention"),
    GranuleContact(sites=usp_pair, waiting=waiting, held=usp_held,
                   release=0.5 / T).named("usp10_retention"),
)
# No granule challenge in the baseline. Supply accessible sites in comparisons.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (sites, held, caprin, usp10, cap_pair, usp_pair, cap_held, usp_held)
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=caprin).named("bl_l05_granule_caprin_access"),
)
