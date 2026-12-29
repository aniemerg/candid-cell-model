"""PMIDs 11562357 and 14570703. Podocin recruits nephrin to
membrane microdomains. Distinguish early surface sorting from
l05_podocin retention of the FYN-associated phosphorylated complex.
Use a pulse of dispersed mature chains instead of equal prepositioned
l05_nephrin_trans.surface. Assume contact competence after partition
and continued competence on podocin release. No new ER export.

At fixed dispersed NPHS1 and opposing sites vary raft oligomers and
compare trans contacts and later FYN retention. Count one local
chain in each dispersed, captured, competent or single-contact state
and two per grouped unit. Each capture withdraws one oligomer from
the same finite pool used for phosphorylated contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_nephrin_trans import surface
from runs.contributions.l05_podocin import raft
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyPodocin(SkaPairing):
    source = "Assume one accessible chain per oligomer, 1/(U T) capture and 2 T escape."


class SlitPartition(Component):
    source = "Assume 1 T successful sorting time and reuse after lateral delivery."
    held: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    oligomer: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    sort = cycle(rate=transit * held, per_cycle=[move(1, held, available), form(1, oligomer)],
                 publish_extent=True)


mobile = cell.stock(cytosol, "dispersed_surface_nphs1", U)
occupied = cell.stock(cytosol, "podocin_sorting_nphs1", U)
parts: tuple[Component, ...] = (
    EarlyPodocin(first=mobile, second=raft, pair=occupied),
    SlitPartition(held=occupied, available=surface, oligomer=raft),
    Access(pool=occupied).named("podocin_sorting_access"),
    Access(pool=raft).named("podocin_raft_access"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, occupied: 0 * U}
