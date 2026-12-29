"""P02654 extracellular APOC1. At fixed triolein and LPL
compare free oleate passage and FATP4 ester formation across
APOC1 input. Count one oleate in each occupied site and retain
APOC1 through exchange. This isolates binding without assigning
direct inhibition of the transport or ligase chemistry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_fatp4 import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OleateBinding(Component):
    source = (
        "PMID 17339654 direct fatty acid binding and about 35% lower "
        "oleate association and esterification in mouse macrophage "
        "comparison. Transfer direction only. Assume a closed bath of "
        "human binding-site equivalents, one accessible acid per site, "
        "0.5/T capture at unit site to match passage and 2 T residence. "
        "Hepatocyte half-life does not specify extracellular clearance."
    )
    sites: Stock = reads_amount(U)
    fatty: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * sites * fatty,
                 per_cycle=[move(1, sites, occupied), spend(1, fatty)], publish_extent=True)
    unbind = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, sites), form(1, fatty)], publish_extent=True)


free = cell.stock(cytosol, "outside_apoc1_sites", U)
bound = cell.stock(cytosol, "outside_apoc1_oleate", U)
parts: tuple[Component, ...] = (
    OleateBinding(sites=free, fatty=outside, occupied=bound),
    Access(pool=outside).named("outside_oleate_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
