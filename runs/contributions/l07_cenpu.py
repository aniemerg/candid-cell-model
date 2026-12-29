"""Separate CENP-Q/U loading from final CENP-R incorporation.

Q71F23. PMID 36085283 human CCAN structure supports a Q/U
heterodimeric coiled coil. PMC6162344 reconstitution supports
cooperative assembly with O/P. Choose reversible nuclear pairing
then attachment to anchored O/P before final CENP-R capture.
This replaces the simultaneous four-part encounter in l07_cenpp.
A soluble Q/U surplus cannot generate docking sites without O/P.

At fixed Q and limiting R vary U, count each Q/U pair in soluble,
tetrameric and completed states. Follow the delay in available R
capture through CDK1 priming and PLK1 docking after exposure.
Count no new U at the change of compartment.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_cenpp import PoContact, bound, q, u, tetramer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class QuAssembly(PoContact):
    source = "Borrow CENP-O/P encounter 1/(U T) and 2 T residence for both contacts."


pair = cell.stock(nucleus, "cenp_qu", U)
parts: tuple[Component, ...] = (
    QuAssembly(scaffold=q, partner=u, assembled=pair).named("nuclear_cenp_qu"),
    QuAssembly(scaffold=bound, partner=pair, assembled=tetramer).named("nuclear_cenp_opqu"),
    RemodelerAccess(pool=pair).named("cenp_qu_access"),
    RemodelerAccess(pool=tetramer).named("cenp_opqu_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
