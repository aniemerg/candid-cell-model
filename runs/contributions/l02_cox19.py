"""Q49B96 PMID 35750769 supports COX19-assisted COX11 copper
coordination in human cells. Borrow COX17 donation from purified yeast
proteins (PMID 15199057). Count transferable Cu(I) site equivalents
on COX11 without assigning oligomer size. Follow a CuB-resolved route
at the COX1:COX4 handoff. For exclusive tracking set the parallel
MitracHandoff.transfer to zero. Include one copper in each completed
module from this route and two in each SCO-dependent CuA completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cox14 import paired, extra, first, free
from runs.contributions.l02_cox17 import loaded, two
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CuBRelay(Component):
    source = (
        "Assume 1 T encounters at unit pools. Resolve a COX19-held "
        "site, release on loading and return two-bridge apo COX17 "
        "without coupled oxidation. Buffer thiol maintenance. Timing "
        "relative to COX4 and COX5A is provisional."
    )
    escort: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    metalated: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * escort * vacant,
                 per_cycle=[move(1, vacant, held), spend(1, escort)])
    load = cycle(rate=encounter * held * donor,
                 per_cycle=[move(1, donor, returned), move(1, held, holo), form(1, escort)])
    insert = cycle(rate=encounter * client * holo,
                   per_cycle=[move(1, client, metalated), move(1, holo, vacant)], publish_extent=True)
    complete = cycle(rate=encounter * metalated * partners,
                     per_cycle=[move(1, metalated, module), spend(1, partners), form(1, site)],
                     publish_extent=True)


escort, vacant, held, holo, metalated = states = tuple(cell.stock(matrix, name, U) for name in (
    "ims_cox19", "ims_cox11_site", "ims_cox19_cox11", "ims_cox11_cui", "mitrac_co1_cox4_cub",
))
parts: tuple[Component, ...] = (
    CuBRelay(escort=escort, vacant=vacant, held=held, donor=loaded, returned=two, holo=holo,
             client=paired, metalated=metalated, partners=extra, module=first, site=free),
    Access(pool=loaded).named("cox17_copper_partition"),
    Access(pool=paired).named("mitrac_cub_access"),
    *(part for name, stock in (("cox19", escort), ("cox11", vacant)) for part in (
        Access(pool=stock).named(name + "_ims_access"),
        synthesis(stock, 0 * U / T, source="Optional mature IMS-facing supply."),
        degradation(stock, 0.05 / T, source="Borrow free MITRAC 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
