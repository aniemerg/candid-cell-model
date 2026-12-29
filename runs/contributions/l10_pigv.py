"""GPI second mannose transfer at the luminal ER face.

Reactome R-HSA-162873 and PMID 15623507 assign PIGV to the second
mannose step in mammalian cells. Use the curated EtNP-substituted Man1
acceptor. Its alpha1-6 extended product joins the l12_pigb Man2 pool.
Each completed Man1 to Man3 progression uses two donor mannoses and
returns two Dol-P. In a closed GPI pulse count Man1 + 2 Man2 + 3 Man3
alongside free donor and competing mannose products.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l12_pigb import MannoseTransfer, donor, man2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


pigv = cell.stock(cytosol, "er_active_pigv", U)
man1 = cell.stock(cytosol, "er_gpi_man1_etnp", U)
# Borrow PIGB low-load 1/(U² T) for comparison at equal enzyme abundance.
transfer = MannoseTransfer(
    active=pigv, donor=donor, carrier=dol_p, target_site=man1, product=man2,
).named("pigv_man2")
parts: tuple[Component, ...] = (
    transfer,
    synthesis(pigv, 0.1 * U / T, source="Assume steady 1 U delivery as for PIGB."),
    degradation(pigv, 0.1 / T, source="Borrow PIGB active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {pigv: 1 * U, man1: 0 * U}
