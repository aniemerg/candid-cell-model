"""Compare TGM2 retention and collagen I cleavage with a mobile
pericellular FN pulse. Include each occupied protease as two MMP14
subunits and one FN equivalent. Track a full fragment set per cleaved
equivalent. Exclude pre-existing matrix and bound integrin ligands.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_mmp14 import dimer, route
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PericellularCleavage(Component):
    source = (
        "P02751, PMC4297120 compares activated MMPs on human plasma "
        "fibronectin. Transfer susceptibility at neutral pH to mobile "
        "FN within reach of surface MMP14. Assume the existing dimer "
        "is competent and borrow collagen I capture and 5 T dwell. "
        "No dimer requirement inferred. Treat fragments as unavailable "
        "to the intact FN crosslinking route. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    relative = parameter(1, nonnegative=True)
    capture = cycle(rate=relative * route.capture * enzyme * substrate,
                    per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    cut = cycle(rate=route.activity * held,
                per_cycle=[move(1, held, products), form(1, enzyme)], publish_extent=True)


held = cell.stock(cytosol, "mmp14_dimer_fn1", U)
products = cell.stock(cytosol, "mmp14_fn1_fragment_sets", U)
parts: tuple[Component, ...] = (
    PericellularCleavage(enzyme=dimer, substrate=free, held=held, products=products),
)
start: dict[Stock, Quantity] = {held: 0 * U, products: 0 * U}
