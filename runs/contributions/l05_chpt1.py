"""Human-GEM MAR07600. Select Golgi CHPT1 (Q8WUD6) using the
same O-16:0/20:4 acceptor as l10_ether_pe. J Lipid Res
S0022-2275(21)00082-1 compares human CPT1 and CEPT1 contributions
to plasmanyl-PC in HEK293 cells. Assign this particular sn-2 chain
as an accessible subset. Leave ER alkenyl CEPT1 separate.

Vary CHPT1 at matched AAG and compare EPT1 plasmanyl-PE and ER
CEPT1 choline demand. Retain one ether chain and one arachidonoyl
chain in either product, returning CMP per headgroup. Hold the
new PC in Golgi during the pulse. Buffer divalent cations and H+.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ether_pe import aag
from runs.contributions.l12_cept1 import cdp_choline, cmp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlkylCholineTransfer(Component):
    source = "Borrow CEPT1 dilute transfer at 1/(U² T), without a fitted species preference."
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * lipid * donor,
                     per_cycle=[move(1, donor, cmp), move(1, lipid, product)], publish_extent=True)


active = cell.stock(cytosol, "golgi_active_chpt1", U)
pc = cell.stock(cytosol, "golgi_plasmanyl_pc_o16_0_20_4", U)
parts: tuple[Component, ...] = (
    AlkylCholineTransfer(enzyme=active, lipid=aag, donor=cdp_choline, cmp=cmp_c, product=pc),
    Access(pool=aag).named("golgi_aag_access"),
    synthesis(active, 0 * U / T, source="Conditional Golgi CHPT1 delivery."),
    degradation(active, 0.02 / T, source="Borrow CEPT1 50 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, pc: 0 * U}
