"""P53701 RHEA:22648, PMID 23150584. Human HCCS attaches one
heme to accessible apocytochrome c in the intermembrane space.
Assume reduced thiols and retention of the ferrous state through
release. Complex IV can accept the first electron from new CYCS.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_cyc1 import active, heme
from runs.contributions.l10_respiration import reduced_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CytochromeCMaturation(Component):
    source = (
        "PMC4200240. Borrow the dilute CYC1 ligation rate with the same "
        "HCCS active amount. Assume negligible enzyme occupancy and 2/T "
        "combined heme access. Pulse apo chains after outer membrane entry."
    )
    synthase: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    prosthetic: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(prosthetic, capacity=limit * prosthetic, grant=proportional)
    attach = cycle(
        rate=activity * synthase * apo * prosthetic,
        per_cycle=[spend(1, apo), spend(1, prosthetic), form(1, holo)], publish_extent=True,
    )


apo = cell.stock(matrix, "ims_apo_cycs", U)
route = CytochromeCMaturation(synthase=active, apo=apo, prosthetic=heme, holo=reduced_c)
# Compare CYC1 loading with and without apo CYCS at fixed FECH input.
# Gain in oxidized plus reduced soluble carrier equals attachment extent.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {apo: 0 * U}
