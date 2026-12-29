"""Q9NS73. MBIP and WDR5 complete a TADA2A-containing ATAC cohort.

PMIDs 18838386 and 19103755, human complex purification and WDR5
associations. Assume one MBIP and one WDR5 in each ATAC complement
and use a reversible intermediate for assembly. No binding order or
isolated dimer lifetime is inferred from copurification. The remaining
set includes KAT14 and SGF29. KAT2A arrives via l07_atac exchange.

Reassign preassembled complements to incomplete sets at equal WDR5.
Compare K14 acetylation and KMT2A recovery with and without MBIP.
Count both subunits in each intermediate, available complement and
active ATAC. No new writer or independent donor budget. Hold free
structural subunits stable over this assembly window.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_atac import partners
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_wdr5 import WdrContact, wdr5
from runs.nuclear_inventory import cell, nucleus


class AtacContact(WdrContact):
    source = "Borrow WDR5-CHD8 contacts at 1/(U T) and 2 T residence for both assembly steps."


mbip, pair, rest = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_mbip", "mbip_wdr5", "atac_without_mbip_wdr5_kat2a",
))
parts: tuple[Component, ...] = (
    AtacContact(scaffold=mbip, partner=wdr5, assembled=pair).named("mbip_wdr5_capture"),
    AtacContact(scaffold=rest, partner=pair, assembled=partners).named("mbip_atac_capture"),
    RemodelerAccess(pool=pair).named("mbip_wdr5_access"),
    RemodelerAccess(pool=partners).named("atac_complement_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
