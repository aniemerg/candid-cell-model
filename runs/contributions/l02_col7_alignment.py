"""Reactome R-HSA-2214324. PMID 3082888 identifies antiparallel
dimers of homotrimers in tissue. Supply secreted intact procollagen VII
in trimer units before NC2 removal per R-HSA-2214330. Lump alignment
and stabilization into committed capture with buffered redox partners.

Assume 1/T initial trimer depletion at 1 U. The factor 1/2 converts
identical-partner consumption to pair events. Count two trimers in each
aligned, BMP1-bound, mature or laminin-bound dimer. Every processed pair
returns six NC2 fragments and releases the competing pro-LOX protease.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_col7a1 import aligned
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenVIIAlignment(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    align = cycle(rate=encounter * free * free,
                  per_cycle=[spend(2, free), form(1, pair)], publish_extent=True)


trimer = cell.stock(cytosol, "extracellular_procollagen_vii_trimer", U)
route = CollagenVIIAlignment(free=trimer, pair=aligned)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {trimer: 0 * U}
