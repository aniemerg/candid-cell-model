"""R-HSA-2395322, calcified type I matrix. PMID 6129847 supports
collagen-derived pyridinoline in vitro. Follow the Reactome donor
assignment. LKNL retains its lysine, HLKNL supplies the second
hydroxylated tip and returns one helical Hyl site for reuse.
Count two hydroxylated tips and one helical lysine per trivalent link.

Assume the mixed-pair encounter rate of l02_hlpyrrole, 0.1/(U T),
and buffered redox partners. Draw from its shared HLKNL allocation.
At fixed HLKNL, LKNL supply competes with hydroxylysyl pyridinoline.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_lknl import stable as lknl
from runs.contributions.l02_hlknl import stable as hlknl
from runs.contributions.l02_hydroxyallysine import helix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysylPyridinoline(Component):
    source = __doc__
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    trivalent: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    alignment = parameter(0.1 / (U * T), nonnegative=True)
    mature = cycle(rate=alignment * acceptor * donor,
                   per_cycle=[spend(1, acceptor), spend(1, donor),
                              form(1, trivalent), form(1, freed)], publish_extent=True)


mature = cell.stock(cytosol, "extracellular_collagen_i_l_pyr", U)
route = LysylPyridinoline(acceptor=lknl, donor=hlknl, trivalent=mature, freed=helix)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {mature: 0 * U}
