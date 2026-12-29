"""O43639. PMC2268406 Table 1 measured both Nck SH2 domains
binding phosphorylated murine nephrin motifs. Transfer binding to the
human podocyte pulse. Pool the three sites as in l10_nephrin. Do not
convert peptide affinities or total hepatocyte copies to free U.
Assume the same 1 U binding scale and 1 T residence as NCK1.

Compare NCK1 occupancy and Arp2/3 recruitment across NCK2 input at
fixed KIRREL1 delivery. Each bound adaptor holds one marked motif
and its phosphate. Neither capture nor release changes phosphate
count. The existing FYN and MYO1C routes supply all marked motifs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cdgap import Cdc42BranchRecruitment
from runs.contributions.l10_nephrin import phospho, filament, arp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotifExchange(Component):
    source = __doc__
    adaptor: Stock = reads_amount(U)
    motif: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(motif, capacity=limit * motif, grant=proportional)
    # Release here and SOS1 capture in l12b_sos1_nck2 both draw on docked NCK2.
    exits = share(held, capacity=limit * held, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * adaptor * motif,
                 per_cycle=[move(1, motif, held), spend(1, adaptor)], publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[move(1, held, motif), form(1, adaptor)])


class Nck2Branch(Cdc42BranchRecruitment):
    source = "Borrow NCK1 effective branch recruitment, assuming permissive N-WASP."


free = cell.stock(cytosol, "free_nck2", U)
held = cell.stock(cytosol, "nphs1_pY_nck2", U)
parts: tuple[Component, ...] = (
    MotifExchange(adaptor=free, motif=phospho, held=held),
    Nck2Branch(signal=held, sides=filament, mobile=arp.free, bound=arp.bound),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
