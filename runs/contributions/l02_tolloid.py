"""Reactome R-HSA-2022141. PMID 11313359 measured purified enzyme
processing efficiencies and studied mouse embryonic fibroblasts.
Borrow mTLL1 and mTLL2 relative efficiencies 1/3 and 1/15 of BMP1
for the same human extracellular copper-loaded pro-LOX cohort.
Assume dilute conditions and l09_bmp1 reference 1/(U T), 2/T shared
precursor access. Keep the BMP1 isoforms unresolved in their owner.
One cut releases one peptide and one active LOX for collagen or elastin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l09_bmp1 import precursor, peptide, oxidase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TolloidProcessing(Component):
    source = __doc__
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    k1 = parameter((1 / 3) / (U * T), nonnegative=True)
    k2 = parameter((1 / 15) / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pro, capacity=limit * pro, grant=proportional)
    cleavage = cycle(rate=(k1 * first + k2 * second) * pro,
                     per_cycle=[move(1, pro, active), form(1, fragment)], publish_extent=True)


tll1 = cell.stock(cytosol, "extracellular_active_tll1", U)
tll2 = cell.stock(cytosol, "extracellular_active_tll2", U)
route = TolloidProcessing(first=tll1, second=tll2, pro=precursor, active=oxidase, fragment=peptide)
parts: tuple[Component, ...] = (
    route,
    # Loss shares free TLL1 with perlecan binding in l02_tll1_perlecan.
    Access(pool=tll1).named("extracellular_tll1_access"),
    # Likewise free TLL2, with l02_tll2_perlecan.
    Access(pool=tll2).named("extracellular_tll2_access"),
    *(part for enzyme in (tll1, tll2) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional mature extracellular tolloid cohort."),
        degradation(enzyme, 0.05 / T, source="Borrow illustrative BMP1 lifetime of 20 T."),
    )),
)
start: dict[Stock, Quantity] = {tll1: 0 * U, tll2: 0 * U}
