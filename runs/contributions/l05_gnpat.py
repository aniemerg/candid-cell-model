"""O15228 RHEA:17657 R-HSA-1483002. PMID 10395968. Follow
GNPAT on the matrix side of the peroxisome. Select a palmitoyl
pulse for l05_catalase.acyl as in l10_pecr. Keep matrix DHAP
separate from cytosolic triose phosphates. Supply matrix ester
to l11_agps before its branch to outer-face reduction.

At fixed matrix DHAP and palmitoyl-CoA compare AGPS conversion,
ACOX1 oxidation and free CoA available to ACAA1. Each transfer
moves one C16 group onto one C3 backbone and releases one CoA.
No free acid release until AGPS exchanges the ester for an ether.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import acyl, peroxisome
from runs.contributions.l08_acot4 import coa
from runs.contributions.l11_agps import ester
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixAcylation(Component):
    source = "Assume 1/T at unit donor and acceptor, dilute initial regime. Buffer protons."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    dhap: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * dhap,
                     per_cycle=[move(1, dhap, ester), spend(1, donor), form(1, coa)], publish_extent=True)


active = cell.stock(peroxisome, "matrix_face_gnpat", U)
dhap = cell.stock(peroxisome, "dihydroxyacetone_phosphate", U)
parts: tuple[Component, ...] = (
    MatrixAcylation(enzyme=active, donor=acyl, dhap=dhap, ester=ester, coa=coa),
    synthesis(active, 0 * U / T, source="Optional mature GNPAT arrival."),
    degradation(active, 0.05 / T, source="Borrow AGPS 20 T lifetime. Hepatocyte 51.0 and 48.6 h "
                "(PMID 29449567) lack hours/T conversion."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dhap: 0 * U}
