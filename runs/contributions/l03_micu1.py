"""Q9BPX6, R-HSA-8953461. PMC5813258 Fig EV1C identifies
IMMP1L maturation of MICU1 on the intermembrane side. Assume
TOM passage and TIM23 stop-transfer sorting under permissive
potential. Pool any earlier targeting peptide processing into
the removed leader. Count a single membrane-associated remnant
equivalent. Use the existing IMS sensor, not a second pore.

CP-6244. The Complex Portal mitochondrial inner membrane peptidase is
IMMP1L with IMMP2L, two catalytic subunits of one complex. The active
peptidase here was one pool named for IMMP1L alone, supplied directly,
so neither subunit could limit it. It is now built from free IMMP1L
and free IMMP2L, one each, and the scarcer of the two limits MICU1
maturation and with it the sensor pairs that gate the calcium
uniporter. Copy counts are not given by the roster, so 1:1 is assumed,
and the other reported clients of this peptidase, among them GPD2 and
cytochrome c1, are not routed through it here: unknown, not zero.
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
first_subunit, second_subunit = (
    cell.stock(matrix, "free_" + name, U) for name in ("immp1l", "immp2l")
)


class PeptidaseAssembly(Component):
    source = (
        "CPX membership of IMMP1L with IMMP2L. Assume one of each per "
        "complex at 1/(U T), the unit encounter this module uses for "
        "sorting, and no dissociation: a complex leaves only by the "
        "retirement below. The supplies hold 1 U of complex and 0.05 U "
        "of each free subunit at that retirement, so the active pool "
        "rests where it did and either subunit can now limit it."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=joining * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, complex_pool)],
                 publish_extent=True)
parts: tuple[Component, ...] = (
    TomTransit(pore=free, cargo=precursor, engaged=outer, delivered=incoming).named("micu1_tom"),
    MicuSorting(slot=sort, incoming=incoming, client=client, anchored=anchored,
                enzyme=enzyme, product=first, leader=leader),
    Access(pool=sort).named("timm23_sort_slot_access"),
    PeptidaseAssembly(first=first_subunit, second=second_subunit,
                      complex_pool=enzyme).named("l03_inner_membrane_peptidase_assembly"),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T PARL lifetime."),
    *(part for subunit, label in ((first_subunit, "immp1l"), (second_subunit, "immp2l"))
      for part in (
        synthesis(subunit, 0.0525 * U / T,
                  source="One per complex at 0.05 U/T plus 0.05/T loss of the 0.05 U free pool."),
        degradation(subunit, 0.05 / T, source="Assume free subunits share the assembled lifetime."),
        Access(pool=subunit).named("free_" + label + "_access"),
    )),
)
# At fixed MICU2 vary IMMP1L. Count precursor and transit states
# plus released leaders as input. Each completion permits one
# CHCHD4-assisted pairing for subsequent MCU calcium entry.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, outer, incoming, client, anchored, leader)}
# Free subunits rest where joining 0.05**2 equals complex loss 0.0025 U/T.
start.update({enzyme: 1 * U, first_subunit: 0.05 * U, second_subunit: 0.05 * U})
