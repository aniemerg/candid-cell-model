"""PMID 21817159, adult mouse ventricular myocytes. Transfer the
direction of faster recovery with intracellular FGF13 to human disc
channels. Leave surface delivery unchanged. Compare unmarked pore
availability and competition for CaMKII marking at fixed recovery
drive. Include bound in both inactive pore and FGF13 balances. Only
the existing conduction components admit sodium.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_scn5a import inactive, surface
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChannelTail(BAF45Binding):
    source = (
        "Assume one FGF13 per available tail, 1/(U T) capture and "
        "2 T mean residence. Resolve post-peak occupancy only without "
        "asserting state-selective affinity."
    )


class DiscRecovery(Component):
    source = (
        "Optional repolarizing interval, off during single-pulse "
        "comparison. Assume 2 T intrinsic recovery and 1 T assisted "
        "recovery, returning FGF13 on completion. No voltage calibration."
    )
    plain: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    repolarized = parameter(0, within=(0, 1))
    basal = parameter(0.5 / T, nonnegative=True)
    assisted = parameter(1 / T, nonnegative=True)
    reset = flow(source=plain, target=available, rate=repolarized * basal * plain)
    rescue = cycle(rate=repolarized * assisted * bound, publish_extent=True,
                   per_cycle=[move(1, bound, available), form(1, factor)])


factor = cell.stock(cytosol, "cardiac_fgf13", U)
bound = cell.stock(cytosol, "inactive_nav15_fgf13", U)
recovery = DiscRecovery(plain=inactive, bound=bound, factor=factor, available=surface)
parts: tuple[Component, ...] = (
    Access(pool=inactive).named("inactive_nav15_access"),
    Access(pool=bound).named("nav15_fgf13_access"),
    ChannelTail(scaffold=inactive, partner=factor, assembled=bound),
    recovery,
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
