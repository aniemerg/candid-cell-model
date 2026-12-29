"""P52597. PMC3223206, human INSR minigene and cell data.
hnRNP F favors exon 11 inclusion and SRSF1 associates with
the enhancer. Assume an F-responsive cohort with available
phosphorylated SRSF1, one of each retained per commitment,
without requiring direct protein contact. Collapse multiple
intronic sites into one effective F recruitment. Match MBNL1
capture and processing (1 T each at unit partners). Compare
INSR-B translation and ACTB bridge formation at equal total
SRSF1 as F varies. Include this intermediate in all three totals.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_hnrnpf import f
from runs.contributions.l04_insr_mbnl1 import InsrInclusion, insr
from runs.contributions.l04_srpk3 import ready
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


bound = cell.stock(nucleus, "insr_hnrnpf_srsf1", U)
parts: tuple[Component, ...] = (
    Access(pool=f).named("hnrnpf_access"),
    InsrInclusion(precursor=insr.pre, factor=f, auxiliary=ready, bound=bound,
                  long=insr.long).named("insr_f_inclusion"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
