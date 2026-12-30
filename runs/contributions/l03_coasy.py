"""MAR04734 Q13057, human COASY dual activities PMID 11923312.
PMID 24360804 supports matrix localization. PMID 40925986
finds a small mitochondrial fraction and predominantly cytosolic
synthesis in human cells. Keep l10_pank4 and CoASH import primary.
Explore whether a pre-existing matrix fraction can recycle free
phosphopantetheine released by NUDT8. Its catalytic availability
in vivo is uncertain. Exclude the acetylated fragment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_nudt8 import pant, coa
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MatrixSalvage(Component):
    source = (
        "Copy the cytosolic COASY sensitivity law in l10_pank4. "
        "Independent domains, buffered Mg and H+, 1 U for the "
        "smaller reported Km in each pair. Retain Q13057 ratios "
        "without assuming an absolute matrix concentration."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    kinase = parameter(1 / (U * U * T), nonnegative=True)
    adenylate = cycle(
        rate=transfer * enzyme * substrate * atp
        / (1 + substrate / (1 * U)) / (1 + atp / ((145 / 34.4) * U)),
        per_cycle=[move(1, substrate, intermediate), spend(1, atp), form(1, ppi)],
        publish_extent=True,
    )
    phosphorylate = cycle(
        rate=kinase * enzyme * intermediate * atp
        / (1 + intermediate / ((16.7 / 7.6) * U)) / (1 + atp / (1 * U)),
        per_cycle=[move(1, intermediate, product), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_coasy", U)
precursor = cell.stock(matrix, "dephospho_coa", U)
parts: tuple[Component, ...] = (
    MatrixSalvage(enzyme=active, substrate=pant, intermediate=precursor, product=coa,
                  atp=atp_m, adp=adp_m, ppi=ppi),
    degradation(active, 0.05 / T, source="Borrow NUDT8 lifetime for a finite cohort without replacement."),
)
# Compare a small enzyme pulse with omission at matched import.
# Each CoA restored for PDC costs two ATP, leaving one ADP,
# one PPi and one adenylate in CoA. The NUDT8 PAP remains.
start: dict[Stock, Quantity] = {active: 0 * U, precursor: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=precursor).named("bl_l03_coasy_precursor_access"),
)
