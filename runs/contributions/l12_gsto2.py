"""Q9H4Y5, PMID 22522127. Use the documented human GSTO2-2
dehydroascorbate reductase activity with a physiological substrate.
Count active-site equivalents of assembled dimers. Share cytosolic
DHA with CLIC1, excluding the separate granule cohort. The net
reaction is DHA + 2 GSH to ascorbate + GSSG with buffered protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_clic1 import dha
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l11_svct1 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VitaminRecovery(Component):
    source = (
        "Assume separable saturation with one limiting GSH encounter "
        "and both half-scales at 1 U. Set maximum 2/T to match the "
        "CLIC1 reference 0.5 U/T at unit inputs. Share DHA at 2/T. "
        "Unresolved thiol exchange intermediates turn over rapidly."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    dha_half = parameter(1 * U, within=(0.001, 1000))
    gsh_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    reduce = cycle(rate=turnover * enzyme * substrate / (dha_half + substrate)
                   * thiol / (gsh_half + thiol),
                   per_cycle=[move(1, substrate, vitamin), spend(2, thiol), form(1, disulfide)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_gsto2_sites", U)
reaction = VitaminRecovery(enzyme=active, substrate=dha, vitamin=inside, thiol=gsh, disulfide=gssg)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.025 * U / T, source="Match CLIC1 reference active site supply."),
    degradation(active, 0.1 / T, source="Borrow CLIC1 10 T lifetime."),
)
# Count two GSH equivalents per GSSG. GSR already handles NADPH use.
start: dict[Stock, Quantity] = {active: 0.25 * U}
