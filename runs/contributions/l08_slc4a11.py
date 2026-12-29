"""Illustrative ammonia-sensitive mitochondrial proton conductance.

Q8NBS3 rows 550263 and 550265 both cite PMID 15525507. The borate efflux
assignment conflicts with HEK cell experiments (PMC3798668 Fig 13) and
direct borate measurements in yeast expressing human SLC4A11 (PMC9315404).
Leave borate and sodium coupling unresolved. Row 550280 and Ogando et al.
PMC6604051 support a different transport context: inner membrane proton
leak in glutamine-fed corneal endothelium. Count inward proton equivalents
available to neither ATP synthase nor calcium uptake after dissipation.
"""

from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Slc4a11Leak(Component):
    source = (
        "PMC6604051. Use small-drive linear conductance at fixed permissive "
        "ammonia exposure. No NH3 cotransport stoichiometry assumed. At 1 U "
        "active channel choose one tenth of starting ATP synthase draw per "
        "unit gradient (8 x 0.01 x 1 x 1 x 3 per T). Matrix protons buffered. "
        "This immediate competition omits oxidative damage and compensating "
        "metabolism, so cannot infer the long-term ATP response."
    )
    channel: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    permeability = parameter(0.024 / (U * T), nonnegative=True)
    leak = flow(
        source=drive, target=external("dissipated_slc4a11_drive"),
        rate=permeability * channel * drive, publish_total=True,
    )


channel = cell.stock(matrix, "active_inner_membrane_slc4a11", U)
supply = synthesis(channel, 0.1 * U / T, source="Assume steady insertion at 1 U functional channels.")
loss = degradation(channel, 0.1 / T, source="Assume a 10 T residence longer than the 4 T observation.")
conductance = Slc4a11Leak(channel=channel, drive=gradient)
# l03_uniporter owns the joint allocation of gradient equivalents.
parts: tuple[Component, ...] = (conductance, supply, loss)
start: dict[Stock, Quantity] = {channel: 1 * U}
