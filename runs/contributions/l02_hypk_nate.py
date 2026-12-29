"""Q9NX55. Can NAA50 redistribute NatA-associated HYPK?

PMID 32042062 human NatE and NatE-HYPK structures support
simultaneous but negatively cooperative binding. Fig 1d reports
HYPK Kd 154.1 +/- 55.3 nM on NatE, about five times weaker than
on NatA. Apply that factor to either final dissociation assuming
common on-rates and matched first binding. Keep the thermodynamic
cycle closed. Fig 2a peptide assay suggests about 50% NatA activity
loss with 100 nM to 1 micromolar NAA50. Transfer only this ratio to
NAA10 clients. Assume HYPK dominates when both partners are bound.
Keep the soluble H4 cohort restricted to free NAA50. No extrapolation
of NAA50 peptide kinetics to H4 or the NAA10 target.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l03_naa50 import active
from runs.contributions.l06_hypk import hypk, bound, n
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NatEAssociation(ProteoglycanRetention):
    source = "Borrow HYPK binding at 1/(U T) and initial 4 T dwell. Shorten final dwell fivefold."


class NatETerminus(Component):
    source = "Reuse NatA donor occupancy and transfer to a single nascent N terminus."
    triple: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    _available = triple / (2 * (donor + n.nata.half)) + four / (15 * (donor + n.nata.half / 14))
    transfer = cycle(rate=n.nata.activity * _available * donor * chain,
                     per_cycle=[move(1, donor, spent), move(1, chain, modified)], publish_extent=True)


triple = cell.stock(cytosol, "naa10_naa15_naa50", U)
four = cell.stock(cytosol, "naa10_naa15_naa50_hypk", U)
parts: tuple[Component, ...] = (
    *(Access(pool=s).named("nate_access_" + label) for s, label in (
        (active, "naa50"), (bound, "hypk_nata"), (triple, "triple"), (four, "four"),
    )),
    NatEAssociation(core=n.active, partner=active, bound=triple).named("nate_assemble"),
    NatEAssociation(core=triple, partner=hypk, bound=four, off=1.25 / T).named("nate_hypk"),
    NatEAssociation(core=bound, partner=active, bound=four, off=1.25 / T).named("hypk_nata_naa50"),
    NatETerminus(triple=triple, four=four, donor=n.acetyl_coa, spent=n.coa,
                 chain=n.engaged, modified=n.modified),
)
# Compare modified completion and soluble H4 at fixed NAA50 across
# HYPK pulses. Add both assemblies to NAA50 and NatA totals, four
# to HYPK. Each resolved transfer releases one CoA.
start: dict[Stock, Quantity] = {triple: 0 * U, four: 0 * U}
