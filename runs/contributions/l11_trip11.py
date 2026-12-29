"""Reserve active Golgi ARF1 for GMAP-210 rather than coat recruitment.

At fixed COPI-eligible Golgi cargo, added free GRAB sites reduce ARF1
available to coatomer and both GAPs. Include anchored once in each
balance (ARF1-GTP + GDP + anchored, free GRAB + anchored). Dissociation
returns GTP-bound ARF1 to the shared face before any hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_arf1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolginAnchoring(Component):
    source = (
        "Reactome R-HSA-8847875, Drin et al. 2008 asymmetric membrane "
        "tethering. Count accessible C-terminal GRAB sites on TRIP11, "
        "one ARF1-GTP per site, without assigning oligomer stoichiometry. "
        "Assume occupancy excludes coat and GAP binding. Use l11_git2 "
        "access allocation and match one unit GAP hazard at 1 U sites. "
        "Assume reversible residence of one coat transit order (1 T). "
        "No tether fusion or new golgin synthesis over this short pulse."
    )
    arf: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    bind = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=bind * arf * free,
                    per_cycle=[move(1, free, anchored), spend(1, arf)], publish_extent=True)
    detach = cycle(rate=release * anchored,
                   per_cycle=[move(1, anchored, free), form(1, arf)])


free = cell.stock(cytosol, "free_trip11_grab_sites", U)
anchored = cell.stock(cytosol, "golgi_trip11_arf1_gtp", U)
anchor = GolginAnchoring(arf=active, free=free, anchored=anchored)
parts: tuple[Component, ...] = (anchor,)
# Optional sites preserve the original switch pulse by default.
start: dict[Stock, Quantity] = {free: 0 * U, anchored: 0 * U}
