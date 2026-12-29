"""Reactome R-HSA-2250301. Type I trivalent sites PMID 1567360.
Pair LKNL and deH-HLNL, retaining one helical Lys and one each of
the hydroxylated and unhydroxylated tips. Assume the remaining Hyl
site becomes accessible again. Small molecule exchange buffered.

Use the l02_lpyr mixed-pair equation at 0.1/(U T). Reuse deH-HLNL
allocation from l02_hlpyrrole and allow two LKNL pool turnovers/T
between the two lysyl products. More aldimine can divert LKNL from
lysyl pyridinoline and compete with hydroxylysyl pyrrole formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_lknl import stable
from runs.contributions.l02_hlnl import link
from runs.contributions.l02_hydroxyallysine import helix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysylPyrrole(Component):
    source = __doc__
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    trivalent: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    alignment = parameter(0.1 / (U * T), nonnegative=True)
    mature = cycle(rate=alignment * acceptor * donor,
                   per_cycle=[spend(1, acceptor), spend(1, donor),
                              form(1, trivalent), form(1, freed)], publish_extent=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor,
                   grant=proportional)


mature = cell.stock(cytosol, "extracellular_collagen_i_l_pyrrole", U)
route = LysylPyrrole(acceptor=stable, donor=link, trivalent=mature, freed=helix)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {mature: 0 * U}
