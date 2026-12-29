"""P62891, PMID 23636399 and 32669547 support one RPL39 per
somatic large subunit. Count eL39 occupancy in a subset of joint
particles before exposing their 28S sites to RPL7A accounting. Assume
rapid nuclear arrival. This ordering is illustrative and implies no
direct protein contact or functional effect on the exit tunnel.

Redistribute RPL7A waiting sets to incomplete. Compare the partition
of new RPL7A between message and particle with varying RPL39 supply.
Include incomplete in large RNA, eL31 and uL15 balances. Each capture
retains one eL39 through subsequent eL37 and GTPBP4 entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_rpl7a import waiting
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TunnelAssembly(Component):
    source = "Borrow RPL7A encounter rate, assuming stable incorporation."
    free: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=association * free * incomplete,
                    per_cycle=[move(1, incomplete, ready), spend(1, free)], publish_extent=True)


free = cell.stock(nucleus, "nuclear_rpl39", U)
incomplete = cell.stock(nucleus, "pre60s_without_rpl39_rpl7a_rpl37", U)
parts: tuple[Component, ...] = (
    TunnelAssembly(free=free, incomplete=incomplete, ready=waiting),
    Access(pool=free).named("rpl39_access"),
    synthesis(free, 0 * U / T, source="Optional imported somatic RPL39."),
    degradation(free, 0.05 / T, source="Borrow free eL37 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, incomplete: 0 * U}
