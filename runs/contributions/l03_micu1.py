"""Q9BPX6, R-HSA-8953461. PMC5813258 Fig EV1C identifies
IMMP1L maturation of MICU1 on the intermembrane side. Assume
TOM passage and TIM23 stop-transfer sorting under permissive
potential. Pool any earlier targeting peptide processing into
the removed leader. Count a single membrane-associated remnant
equivalent. Use the existing IMS sensor, not a second pore.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_micu1 import first
from runs.contributions.l03_timm23_sort import free as sort
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MicuSorting(Component):
    source = (
        "Use the COX4I1 unit-input SORT capture and lateral "
        "release times. Assume 1/T cleavage at unit active "
        "IMMP1L complex on the IMS side. Buffer water."
    )
    slot: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=k * slot * incoming, per_cycle=[move(1, incoming, client), spend(1, slot)])
    insert = cycle(rate=release * client, per_cycle=[move(1, client, anchored), form(1, slot)])
    mature = cycle(rate=k * enzyme * anchored,
                   per_cycle=[move(1, anchored, product), form(1, leader)], publish_extent=True)


precursor = cell.stock(cytosol, "precursor_micu1", U)
outer = cell.stock(cytosol, "tom_engaged_micu1", U)
incoming, client, anchored, enzyme, leader = (
    cell.stock(matrix, name, U) for name in (
        "ims_pre_micu1", "timm23_sort_micu1", "inner_membrane_pre_micu1",
        "ims_active_immp1l", "removed_micu1_leader",
    )
)
parts: tuple[Component, ...] = (
    TomTransit(pore=free, cargo=precursor, engaged=outer, delivered=incoming).named("micu1_tom"),
    MicuSorting(slot=sort, incoming=incoming, client=client, anchored=anchored,
                enzyme=enzyme, product=first, leader=leader),
    Access(pool=sort).named("timm23_sort_slot_access"),
    synthesis(enzyme, 0.05 * U / T, source="Balance unit IMMP1L capacity."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T PARL lifetime."),
)
# At fixed MICU2 vary IMMP1L. Count precursor and transit states
# plus released leaders as input. Each completion permits one
# CHCHD4-assisted pairing for subsequent MCU calcium entry.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, outer, incoming, client, anchored, leader)}
start[enzyme] = 1 * U
