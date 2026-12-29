"""R-HSA-5617458, P49639 and PMID 9191052. Use an optional
developmental transcript pulse of the DNA-binding HOXA1 isoform.
Assume rapid nuclear import after cytosolic translation and
resolve reversible 1:1 PBX1 pairing with DNA availability implicit.
No expression program or positional pattern inferred.

Compare equal PBX1 with and without HOXA1 RNA for free ribosomes
and available PBX1. Each protein completion restores one ribosome.
Pair carries one of each regulator. Only free protein turns over.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hoxa1_message", "hoxa1_inactive", "hoxa1_ribosomes")
)
free = cell.stock(nucleus, "available_hoxa1", U)
pbx = cell.stock(nucleus, "available_pbx1", U)
pair = cell.stock(nucleus, "hoxa1_pbx1", U)
parts: tuple[Component, ...] = (
    # Borrow generic 4 T template life, 1/(U T) loading and 1/T completion.
    tr.MessageDecay(message=message, inactive=inactive).named("hoxa1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_hoxa1"),
    Access(pool=free).named("hoxa1_access"),
    Access(pool=pbx).named("pbx1_access"),
    synthesis(pbx, 0 * U / T, source="Optional nuclear partner pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime beyond message pulse."),
    degradation(pbx, 0.05 / T, source="Match free HOXA1 lifetime."),
    # Assume 1 T unit capture and 2 T residence for nuclear partners.
    CapPartner(cap=free, partner=pbx, occupied=pair, association=1 / (U * T)).named("hoxa1_pbx1_pair"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, free, pbx, pair)}
