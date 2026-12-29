"""P53701 RHEA:22648, PMID 23150584. Human HCCS attaches one
heme to accessible apocytochrome c in the intermembrane space.
Assume reduced thiols and retention of the ferrous state through
release. Complex IV can accept the first electron from new CYCS.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_cyc1 import active, loaded
from runs.contributions.l10_respiration import reduced_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CytochromeCMaturation(Component):
    source = (
        "PMC4200240. Borrow the dilute CYC1 ligation rate with the same "
        "heme-bound HCCS stock. Return free synthase at holo release. "
        " Pulse apo chains after outer membrane entry."
    )
    synthase: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(
        rate=activity * loaded * apo,
        per_cycle=[spend(1, apo), spend(1, loaded), form(1, synthase), form(1, holo)], publish_extent=True,
    )


apo = cell.stock(matrix, "ims_apo_cycs", U)
route = CytochromeCMaturation(synthase=active, apo=apo, loaded=loaded, holo=reduced_c)
# Compare CYC1 loading with and without apo CYCS at fixed FECH input.
# Heme loaded minus both ligations gives the change in occupied HCCS.
# Gain in oxidized plus reduced soluble carrier equals attachment extent.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {apo: 0 * U}
