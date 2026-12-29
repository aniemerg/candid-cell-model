"""Q8IZ73 RHEA:42544. Human mapping PMID 41136621 separates
cytosolic and mitochondrial U32 sites. Use distinct eligible
cytosolic RNA equivalents only. The 19 cytosolic sites reported
do not fix the size of this input. Exclude molecules already
supplied to U31 and U34 to avoid counting a carrier twice.

Keep total competing RNA fixed while redistributing U31 and U32.
Equal assumed kinetics predict equal total RPUSD2 occupation for
either class. Vary only U32 release to examine sensitivity of U31
marking and Ile charging to unequal residence. Track one RNA in
each state and one shared enzyme per occupied RNA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_rpusd2 import WobbleIsomerization, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LoopIsomerization(WobbleIsomerization):
    source = "RHEA:42544. Borrow U34 1/(U T) encounter and 1/T release without assigning preference."


substrate, occupied, product = (cell.stock(cytosol, name, U) for name in (
    "eligible_cytosolic_trna_u32", "rpusd2_trna_u32", "cytosolic_trna_psi32",
))
route = LoopIsomerization(enzyme=active, substrate=substrate, occupied=occupied, product=product)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (substrate, occupied, product)}
