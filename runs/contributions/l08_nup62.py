"""Postmitotic central channel formation, Reactome R-HSA-9634219.

PMID 22171326 supports NUP93-dependent central channel recruitment
in Xenopus extracts. Adopt the Reactome 32-copy assignment for the
human scenario. One precursor is a chromatin-linked NUP93 complex
with NUP188, NDC1, POM121 and AHCTF1. Count one each NUP62, NUP58,
NUP54 per supplied trimer. Assume other transport requirements met.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions.l05_xpot import reaction
from runs.export_inventory import REFERENCE_CHANNELS, channel as channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentralChannelAssembly(Component):
    source = (
        "Assume completion over 1 T at 32 U trimer. Collapse partial "
        "occupancies into a single effective completion flux. Use 1 U "
        "existing channel equivalents for the default XPOT transit "
        "coefficient and assume low traffic per channel. No absolute "
        "copy number per cell or measured conductance implied."
    )
    trimers: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    passage: Flow = reads_flow(U / T)
    recruitment = parameter(1 / (32 * U * T), nonnegative=True)
    background = parameter(REFERENCE_CHANNELS, within=(0.001, 1000))
    assemble = cycle(rate=recruitment * trimers * scaffold,
                     per_cycle=[spend(32, trimers), move(1, scaffold, channel)],
                     publish_extent=True)
    access = control(target=passage, replace=passage.baseline * (background + channel) / background)


trimers = cell.stock(cytosol, "nup62_58_54", U)
scaffold = cell.stock(cytosol, "ne_nup93_nup188_ndc1_pom121_ahctf1_chromatin", U)
route = CentralChannelAssembly(trimers=trimers, scaffold=scaffold, channel=channel,
                               passage=reaction.cross)
parts: tuple[Component, ...] = (route,)
# At fixed scaffold and XPOT cargo vary trimer and follow crossing.
# Conserve scaffold + channel and trimers + 32*channel over this pulse.
start: dict[Stock, Quantity] = {trimers: 0 * U, scaffold: 0 * U, channel: 0 * U}
