"""O00303. PMID 21124883, mammalian activated Notch assays.
Follow a distinct monoubiquitinated endosomal S2-stub pulse.
Select deubiquitination before gamma-secretase cleavage as one
possible order. The existing DTX4 route already removes its
own package and cannot supply an extra ubiquitin here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_aph1a import stub
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NotchEditing(Component):
    source = (
        "One Deltex1 scaffold per accessible stub. Assume 1 T "
        "encounter and 2 T residence matching the HSPA8 cargo "
        "scale. Use 1/(U T) editing as for UCHL3 with permissive "
        "metal and water. Restrict EIF3F to the DUB-active subset "
        "outside translation complexes. Retain both proteins."
    )
    tagged: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * tagged * scaffold,
                 per_cycle=[move(1, tagged, bound), spend(1, scaffold)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, tagged), form(1, scaffold)])
    edit = cycle(rate=activity * enzyme * bound,
                 per_cycle=[move(1, bound, stub), form(1, scaffold), form(1, ub)], publish_extent=True)


tagged, scaffold, bound, active = (
    cell.stock(cytosol, name, U) for name in (
        "endosomal_monoub_notch1_s2", "available_dtx1", "dtx1_monoub_notch1_s2", "dub_active_eif3f",
    )
)
parts: tuple[Component, ...] = (
    NotchEditing(tagged=tagged, scaffold=scaffold, bound=bound, enzyme=active, stub=stub, ub=ubiquitin),
    Access(pool=bound).named("dtx1_notch1_access"),
    # l09_itch_dtx lets ITCH draw on free DTX1 beside stub binding. One policy, published here.
    Access(pool=scaffold).named("available_dtx1_access"),
    synthesis(active, 0.1 * U / T, source="Assume unit accessible DUB supply as for UCHL3."),
    degradation(active, 0.1 / T, source="Borrow UCHL3 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, scaffold: 0 * U, bound: 0 * U, active: 1 * U}
