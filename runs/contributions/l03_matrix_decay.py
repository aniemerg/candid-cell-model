"""LRPPRC:SLIRP protects the existing delivery cohort in the matrix.

Reactome R-HSA-9837034 binding is owned by l12_lrpprc. PMID 22661577
(HeLa cells) supports suppression of PNPase/SUV3-mediated decay.
Extend the original short-pulse approximation to allow loss while free.
One U tracks a whole message equivalent even after fragmentation.
Free + loaded + degraded is constant for this closed cohort. Less
loaded carrier reduces the initiation term already read by MRPS10.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, spend, parameter, proportional, reads_amount, share
from runs.contributions.l12_lrpprc import message
from runs.contributions.l10_exchange import adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixDecay(Component):
    source = (
        "PMID 22661577. Assume complete protection during occupancy. "
        "At 1 U active matrix complex and 1 U Pi allow a 20 T mean free lifetime, "
        "slow against 1/T delivery at unit SSU. Q8TCS8 RHEA:22096. "
        "Assume a free polyadenylated cohort committed to decay on "
        "the first terminal A removal. Count the remaining body as "
        "a retired template. No unwinding for an accessible single "
        "strand. Assume 1 U phosphate midpoint. Cap combined loading and removal at twice the "
        "unit-carrier loading hazard."
    )
    enzyme: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    clearance = parameter(0.1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    digest = cycle(
        rate=clearance * enzyme * exposed * pi / (1 * U + pi),
        per_cycle=[spend(1, exposed), spend(1, pi), form(1, fragments), form(1, adp)],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "active_pnpt1_supv3l1", U)
fragments = cell.stock(matrix, "degraded_matrix_template_equivalents", U)
decay = MatrixDecay(enzyme=enzyme, exposed=message, fragments=fragments, pi=phosphate, adp=adp_m)
# Human hepatocyte PNPT1 half-lives 133.781 and 130.68 h (PMID
# 29449567 Data 2 row 3498) pool compartments. Retain the assumed
# free matrix trimer plus SUPV3L1 dimer turnover below. Each retired
# RNA here provides one ADP for matrix ATP synthesis.
parts: tuple[Component, ...] = (
    decay,
    synthesis(enzyme, 0.05 * U / T, source="Assume assembly and matrix delivery balance unit stock."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T matrix lifetime from TRMT61B."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, fragments: 0 * U}
