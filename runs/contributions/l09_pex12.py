"""O00623. Supplement the preassembled peroxisomal cohort with
individual membrane-inserted RING partners. Count one PEX12 in
each channel, available site and downstream occupied site, through
PEX5 extraction or sequestration by pexophagy. Both PTS1 and PTS2
use the same sites. Reuse resident tagging and extraction chemistry.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5 import available
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChannelAssembly(Component):
    source = (
        "PMID 35768507, fungal cryo-EM structure. Borrow one PEX2, "
        "PEX10 and PEX12 per human channel. Assume cooperative "
        "completion at 1 T for unit inputs, 2 T unpaired residence "
        "and one existing PEX13/14 docking equivalent per operational "
        "site. No assignment of independent PEX12 catalysis."
    )
    pex2: Stock = reads_amount(U)
    pex10: Stock = reads_amount(U)
    pex12: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    dock: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=assembly * pex2 * pex10 * pex12,
                  per_cycle=[move(1, pex12, channel), spend(1, pex2), spend(1, pex10)])
    split = cycle(rate=release * channel,
                  per_cycle=[move(1, channel, pex12), form(1, pex2), form(1, pex10)])
    engage = cycle(rate=pairing * channel * dock,
                   per_cycle=[move(1, channel, site), spend(1, dock)], publish_extent=True)


pex2, pex10, pex12, channel, dock = (
    cell.stock(cytosol, "peroxisomal_" + name, U)
    for name in ("free_pex2", "free_pex10", "free_pex12", "ring_channel", "free_pex13_14")
)
parts: tuple[Component, ...] = (
    ChannelAssembly(pex2=pex2, pex10=pex10, pex12=pex12, channel=channel, dock=dock, site=available).named("pex12_channelassembly"),
    Access(pool=channel).named("pex_ring_channel_access"),
)
# PEX10 and PEX12 are stable over a short assembly pulse. Free PEX2 turns
# over in l09_pex2_redox and starts at its supply balance there.
start: dict[Stock, Quantity] = {pex2: 0.1 * U, **{s: 0 * U for s in (pex10, pex12, channel, dock)}}
