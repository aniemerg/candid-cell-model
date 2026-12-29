"""Optional alternative acetylase on the existing NatA client cohort.

Q9BSU3 row 650911 (IDA, PMID 16638120). PMC6063908 describes restricted
NAA11 expression and functional NatA reconstitution with NAA15. Supply
a separately assembled NAA11-NAA15 pulse. No exchange of already committed
NAA15 is assumed. Borrow the NAA10 donor response for matched eligible
termini, leaving expression level and relative potency adjustable.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_nata as n
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeNatA(Component):
    source = (
        "GO:0004596. Match the existing 2/(U T) dilute client rate and "
        "donor half-point. A successful transfer moves the ribosome "
        "into the shared modified cohort, excluding repeat acetylation."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * engaged / (donor + n.nata.half),
        per_cycle=[spend(1, donor), spend(1, engaged), form(1, coa), form(1, modified)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_naa11_naa15", U)
reaction = AlternativeNatA(enzyme=active, donor=n.acetyl_coa, coa=n.coa,
                            engaged=n.engaged, modified=n.modified)
supply = synthesis(active, 0 * U / T, source="No additional assembly in a closed pulse.")
loss = degradation(active, 0.1 / T, source="Borrow the reference NatA 10 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Compare 0.25 U additional complex against none at fixed client message.
# Both transfer extents together account for modified and completed clients.
start: dict[Stock, Quantity] = {active: 0 * U}
