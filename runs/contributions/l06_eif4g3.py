"""An optional, separately supplied eIF4GII cohort competing at MAP1B caps.

R03 O43432 rows 43584 (TAS) and 43589 (IPI, P06730). Gradi et al.,
PMID 9418880, HeLa cap-affinity copurification and interaction assays
support the eIF4E-scaffold complex. eIF4E remains the cap reader.
Assume available eIF4A and eIF3 and equal effective scaffold kinetics.
MAP1B recruitment is a hypothesis, with no paralogue preference inferred.

For a fixed-total comparison, transfer part of l05_cap.scaffold into
free at the start of a cap pulse. Keep the remainder as other eIF4G.
Conserve free + licensed for the resolved scaffold. Count licensed in
the cap balance too. Compare l05_cap.translate completion and competing
CYFIP1 occupancy with the same pulse lacking the added scaffold.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l05_cap as cap, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldStart(Component):
    source = (
        "PMID 9418880 supports translation competence of eIF4GII. "
        "Borrow the illustrative Translation.loading constant and the "
        "existing ribosome allocation. Both starts feed the same MAP1B "
        "engagement with a single completion and product owner."
    )
    template: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    initiate = flow(
        source=available, target=engaged, rate=loading * template * available,
        publish_total=True,
    )


free = cell.stock(cytosol, "resolved_eif4g3", U)
licensed = cell.stock(cytosol, "map1b_eif4g3_cap", U)
permit = cap.CapPartner(cap=cap.cap, partner=free, occupied=licensed).named("map1b_eif4g3")
initiation = ScaffoldStart(template=licensed, available=tr.free, engaged=cap.engaged)
parts: tuple[Component, ...] = (permit, initiation)
# No extra factor on top of the existing pooled cohort. As in l05_cap,
# synthesis and loss are neglected during short scaffold redistribution.
start: dict[Stock, Quantity] = {free: 0 * U, licensed: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=licensed).named("bl_l06_eif4g3_licensed_access"),
)
