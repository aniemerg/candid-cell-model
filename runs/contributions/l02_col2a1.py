"""R-HSA-8944263. Three ER pro-alpha1(II) chains form one
type II procollagen. Supply assembly-ready chains in a cartilage pulse.
Lump helix completion into association and use shared COPII export.
Assume 1 U/T assembly at 3 U chain and 2 T post-Golgi residence
including propeptide removal by analogy to l02_col10a1.

For the heterotypic subset (PMID 7642541), require one adjacent
type XI partner per secreted type II at assumed 1/(U T). Provide one
tip and one helical site to l02_cartilage_lox per encounter without
assigning orientation. Count the pair once via its tip lineage through
LOX occupancy, aldehyde, link and type X binding. Omit direct site
pulses when using this upstream source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_cartilage_lox import tip, helix
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CartilageTypeII(Component):
    source = __doc__
    chain: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    fibril: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    helix: Stock = reads_amount(U)
    association = parameter((1 / 27) / (U * U * T), nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    align = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * chain * chain * chain,
                     per_cycle=[spend(3, chain), form(1, folded)], publish_extent=True)
    secrete = flow(source=golgi, target=fibril, rate=delivery * golgi)
    pair = cycle(rate=align * fibril * partner,
                 per_cycle=[spend(1, fibril), spend(1, partner), form(1, tip), form(1, helix)],
                 publish_extent=True)


chain, folded, loaded, outbound, golgi, fibril, partner = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_col2a1_chain", "er_procollagen_ii", "procollagen_ii_loaded",
        "procollagen_ii_outbound", "golgi_procollagen_ii", "matrix_collagen_ii",
        "matrix_collagen_xi_available",
    )
)
parts: tuple[Component, ...] = (
    CartilageTypeII(chain=chain, folded=folded, golgi=golgi, fibril=fibril,
                    partner=partner, tip=tip, helix=helix),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_ii_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
