"""R-HSA-2395324, type I trivalent sites PMID 1567360.
One HLKNL and one deH-HLNL yield one hydroxylysyl-pyrrole with
one hydroxylated tip, one unhydroxylated tip and one helical Hyl.
Return the remaining Hyl as an accessible collagen site as in l02_hlpyr.
Ignore small molecule exchange during ring formation.

Assume 0.1/(U T) for distinct partners, matching the initial fractional
HLKNL loss to pyridinoline at unit amounts. Share both divalent pools
at 2/T. Additional allysine can divert HLKNL from pyridinoline while
protecting the captured deH-HLNL sites from hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_hlknl import stable
from runs.contributions.l02_hlnl import link
from runs.contributions.l02_hydroxyallysine import helix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxylysylPyrrole(Component):
    source = __doc__
    ketoimine: Stock = reads_amount(U)
    aldimine: Stock = reads_amount(U)
    trivalent: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    alignment = parameter(0.1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    keto_access = share(ketoimine, capacity=limit * ketoimine, grant=proportional)
    aldi_access = share(aldimine, capacity=limit * aldimine, grant=proportional)
    mature = cycle(rate=alignment * ketoimine * aldimine,
                   per_cycle=[spend(1, ketoimine), spend(1, aldimine),
                              form(1, trivalent), form(1, freed)], publish_extent=True)


mature = cell.stock(cytosol, "extracellular_collagen_i_hl_pyrrole", U)
route = HydroxylysylPyrrole(ketoimine=stable, aldimine=link, trivalent=mature, freed=helix)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {mature: 0 * U}
