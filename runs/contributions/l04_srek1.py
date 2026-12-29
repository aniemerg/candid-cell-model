"""PMC85584. Purified SR proteins and splicing extracts support
SRrp86 association and inhibition of ASF/SF2 and SC35 activity.
Represent competition as transient exclusion from the existing U1
bridges and SRSF1 export pathway. Assume the available phosphorylated
SRSF1 form participates. Do not transfer reporter splice preferences
to ACTB or ALDH2 or impose repression of SRp20.

At matched U1 and incoming RNAs vary SREK1 for SF1 handoff. Then
vary SRSF2 and follow competing SRSF1 availability. Free SREK1 plus
both complexes is conserved. Each complex holds one SR protein,
with SRSF1 phosphorylation unchanged on release.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_sf2_bridge as sf2, l04_srsf2 as sc35
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


free, first, second = (
    cell.stock(nucleus, key, U) for key in ("available_srek1", "srek1_srsf1", "srek1_srsf2")
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("srek1_access"),
    # Assume equal 1 T unit binding as for bridge formation and 2 T occupancy.
    CapPartner(cap=free, partner=sf2.ready, occupied=first,
               association=1 / (U * T)).named("srek1_sf2_binding"),
    CapPartner(cap=free, partner=sc35.free, occupied=second,
               association=1 / (U * T)).named("srek1_sc35_binding"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, first, second)}
