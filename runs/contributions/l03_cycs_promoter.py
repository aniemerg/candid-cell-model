"""R-HSA-2466370. Follow CYCS induction through cytosolic
translation to the IMS-accessible apo chain (PMID 23150584).
Treat outer membrane access as a separate delay before HCCS
ligation. No TIM transit, matrix targeting or leader cleavage.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_alas1_promoter import beta
from runs.contributions.l03_atp5b_promoter import RespiratoryTarget
from runs.contributions.l03_hccs import apo
from runs.contributions.l03_tfam_promoter import nrf1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CycsInduction(RespiratoryTarget):
    source = (
        "Assume equal NRF1 dimer and PGC-1 beta recruitment and "
        "transcript production to ATP5B. Borrow one T for outer "
        "membrane passage alone. Count only accessible apo chains."
    )


locus = cell.stock(nucleus, "cycs_promoter", U)
bound = cell.stock(nucleus, "cycs_nrf1_ppargc1b", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "cycs_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    CycsInduction(factor=nrf1, coactivator=beta, locus=locus, bound=bound,
                  message=message, precursor=precursor, imported=apo),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_cycs"),
    tr.MessageDecay(message=message, inactive=inactive).named("cycs_decay"),
)
# Vary accessible CYCS at matched ALAS1. Count translated chains
# as precursor plus apo plus HCCS attachment extent. Compare CYC1 loading.
start: dict[Stock, Quantity] = {
    locus: 0 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
