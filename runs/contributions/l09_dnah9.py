"""Q96MX6. Restrict to motile airway cytosol, supplying precursor
instead of folded DNAH9. PMC6727741 shows WDR92-dependent outer-arm
heavy-chain stability in Chlamydomonas. Extrapolate to human distal
DNAH9 and the proposed PIH1D2 platform (PMC8995097), without claiming
direct binding or a ubiquitin linkage. Compare distal core production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount, spend
from runs.contributions.l12_dnaaf10 import occupied
from runs.contributions.l12_shulin import h9
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DistalStabilization(Component):
    source = (
        "One protected heavy chain per loaded platform. Borrow 1 T encounter "
        "at 1 U and 2 T occupancy from AirwayAssembly. Assume exposed loss "
        "on the same 2 T scale. Release absorbs unresolved folding partners "
        "at fixed availability. Rejects count intact-chain equivalents."
    )
    exposed: Stock = reads_amount(U)
    rejected: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    failure = parameter(0.5 / T, nonnegative=True)
    finish = parameter(0.5 / T, nonnegative=True)
    lose = cycle(rate=failure * exposed, per_cycle=[move(1, exposed, rejected)])
    bind = cycle(rate=capture * exposed * platform,
                 per_cycle=[move(1, exposed, protected), spend(1, platform)])
    mature = cycle(rate=finish * protected, per_cycle=[move(1, protected, ready), form(1, platform)],
                   publish_extent=True)


precursor, bound, lost = (cell.stock(cytosol, key, U) for key in (
    "labile_dnah9", "wdr92_platform_dnah9", "failed_dnah9"))
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("wdr92_platform_access"),
    Access(pool=precursor).named("dnah9_precursor_access"),
    DistalStabilization(exposed=precursor, rejected=lost, platform=occupied, protected=bound, ready=h9),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, bound, lost)}
