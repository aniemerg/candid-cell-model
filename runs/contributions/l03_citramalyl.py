"""Human-GEM 2.2.0 MAR08664 and MAR08666. PMC5827971
supports human CLYBL as a citramalyl-CoA lyase. Follow an
optional finite matrix itaconyl-CoA input. Select the (3S)
product of AUH hydration from Human-GEM. Buffer water and H+.
No induction or source of the incoming ester assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pdk4 import substrate, acetyl_coa
from runs.contributions.l06_auh import auh
from runs.contributions.l11_clybl import active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CitramalylCleavage(Component):
    source = (
        "Assume dilute forward fluxes at 1/(U T) like the malyl-CoA "
        "pulse. Ignore saturation by alternative clients. Both enzymes "
        "retain their existing supply and loss."
    )
    hydratase: Stock = reads_amount(U)
    lyase: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    hydrated: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    hydration = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    hydrate = cycle(rate=hydration * hydratase * incoming,
                    per_cycle=[move(1, incoming, hydrated)], publish_extent=True)
    split = cycle(rate=cleavage * lyase * hydrated,
                  per_cycle=[move(1, hydrated, acetyl), form(1, pyruvate)], publish_extent=True)


incoming = cell.stock(matrix, "itaconyl_coa", U)
hydrated = cell.stock(matrix, "s_citramalyl_coa", U)
parts: tuple[Component, ...] = (
    CitramalylCleavage(hydratase=auh, lyase=active, incoming=incoming, hydrated=hydrated,
                       acetyl=acetyl_coa, pyruvate=substrate),
)
# One C5 yields C2 for citrate synthase and C3 for PDH or PC.
# The ester CoA stays with acetyl even if PDH consumes another CoA.
start: dict[Stock, Quantity] = {incoming: 0 * U, hydrated: 0 * U}
