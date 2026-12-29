"""R-HSA-2395302, Reiser et al. PMID 1348714. Follow the initial
hydroxyallysine–hydroxylysine Schiff base from l02_hydroxyallysine.
Spontaneous Amadori rearrangement conserves both sites, while hydrolysis
returns the helical site for competing deH-HLNL formation.

Assume buffered water and 1/T rearrangement versus 0.25/T initial
hydrolysis borrowed from the labile deH-HLNL model. Ignore hydrolysis
of the more stable ketoimine over this window. Add one ketoimine per
tip and per helical site in the respective type I balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_hydroxyallysine import linked, aldehyde, helix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxylysineAmadori(Component):
    source = __doc__
    initial: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    conversion = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    rearrange = flow(source=initial, target=stable, rate=conversion * initial, publish_total=True)
    release = cycle(rate=hydrolysis * initial,
                    per_cycle=[move(1, initial, tip), form(1, site)], publish_extent=True)


stable = cell.stock(cytosol, "extracellular_collagen_i_hlknl", U)
route = HydroxylysineAmadori(initial=linked, stable=stable, tip=aldehyde, site=helix)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {stable: 0 * U}
