"""A defined ER lipid-linked Man7GlcNAc2 pulse competes with POMT.

Q9BV10 RHEA:29535, PMID 10336995 and NCBI Gene 79087 support transfer
of the eighth mannose in alpha-1,6 linkage. Use the ER boundary convention
and donor allocation of l12_pigb. Man8 remains an intermediate requiring
further extension before the mature donor stage of l02_ost.

At fixed positive donor supply compare POMT and PIGB extents with and
without this pulse. Sum all three extents for donor expenditure. Each
new Man8 returns one donor dolichyl phosphate while its oligosaccharide
retains the original diphosphodolichol. Conserve Man7 plus Man8.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l12_pigb import MannoseTransfer, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "er_active_alg12", U)
man7 = cell.stock(cytosol, "er_dol_pp_man7_glcnac2", U)
man8 = cell.stock(cytosol, "er_dol_pp_man8_glcnac2", U)
# Borrow matched PIGB transfer scale, rapid carrier return and buffered H+.
transfer = MannoseTransfer(active=active, donor=donor, carrier=dol_p, target_site=man7,
                           product=man8).named("alg12_man8")
supply = synthesis(active, 0.1 * U / T, source="Assume steady ER delivery matching PIGB.")
loss = degradation(active, 0.1 / T, source="Borrow PIGB mean active lifetime of 10 T.")
parts: tuple[Component, ...] = (transfer, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, man7: 0 * U, man8: 0 * U}
