"""R-HSA-8938773, PMIDs 24979766 and 26216882. Use the existing
first transfer and two additional UBE2L3 conjugates per K48
product. Follow cytosolic PRKDC only. Compare free donor available
for other RBR clients after a common monoubiquitinated pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_rnf144a import EndosomalRbr, active, tagged, charged, idle
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RnfRepeat(EndosomalRbr):
    source = (
        "Assume distributive rebinding after each transfer. Borrow "
        "initial 1/(U T) association, 2 T escape and 0.5 T for each "
        "thiol relay. Use curated tri-Ub endpoint without asserting "
        "a universal proteasomal recognition threshold."
    )


two = cell.stock(cytosol, "k48_diub_prkdc", U)
three = cell.stock(cytosol, "k48_triub_prkdc", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {two: 0 * U, three: 0 * U}
for n, previous, product in ((2, tagged, two), (3, two, three)):
    pair, ternary, intermediate = states = tuple(
        cell.stock(cytosol, f"rnf144a_add_{n}_prkdc_{name}", U)
        for name in ("pair", "ube2l3_ub", "thiol")
    )
    parts += (
        RnfRepeat(enzyme=active, client=previous, pair=pair, charged=charged, ternary=ternary,
                  intermediate=intermediate, idle=idle, tagged=product).named(f"prkdc_extend_{n}"),
        Access(pool=pair).named(f"prkdc_pair_{n}_access"),
    )
    # Each holds one PRKDC and RNF144A. Pair has n-1 Ub, others n.
    start.update({s: 0 * U for s in states})
