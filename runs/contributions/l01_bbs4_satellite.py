"""BBS4 recruitment to PCM1 competes with final coat closure.

Q96RK4. PMID 15107855 reports BBS4 interaction with PCM1 and
p150-glued of dynactin. Use one free BBS4 from the open-coat
scenario per accessible satellite site and recruit a preassembled
dynactin equivalent. Stop at recruitment before motor-driven travel.

At fixed BBS4 and BBSome precursors vary PCM1 sites. Compare coat
closure, C2CD3 capture and available dynactin for other adaptors.
Both intermediate states hold one site and BBS4. Only the second
also holds dynactin. No preassembled coats are opened.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_bbs5 import four
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteBridge(TransContact):
    source = (
        "Assume ordered capture and reverse release with the same unit "
        "encounter as coat closure and 2 T residence per contact."
    )


bound = cell.stock(cytosol, "pcm1_bbs4", U)
loaded = cell.stock(cytosol, "pcm1_bbs4_dynactin", U)
parts: tuple[Component, ...] = (
    Access(pool=four).named("bbs4_access"),
    Access(pool=bound).named("pcm1_bbs4_access"),
    SatelliteBridge(receptor=four, sites=slots, occupied=bound).named("bbs4_pcm1"),
    SatelliteBridge(receptor=bound, sites=dynactin, occupied=loaded).named("bbs4_dynactin"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, loaded: 0 * U}
