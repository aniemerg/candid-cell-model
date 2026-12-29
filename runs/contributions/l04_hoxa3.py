"""R-HSA-5617643. PMC7769617 mouse embryonic branchial arch
binding supports HOXA3 co-occupancy with PBX and MEIS. Transfer
this to a conditional human nuclear cohort. Use PBX1 and MEIS2
as available family representatives. Assume one cofactor of each
per DNA-supported assembly and rapid import of translated HOXA3.
Binding order effective. No enhancer output or exclusive specificity
inferred. Occupancy sequesters MEIS2 from CRBN-mediated turnover.

Compare equal PBX1 and MEIS2 pulses with and without HOXA3 RNA for
free ribosomes, HOXA1:PBX1 and free MEIS2. One PBX1 in both bound
forms. Only complete assemblies also reserve one HOXA3.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_hoxa1 as first, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_crbn import client as meis2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hoxa3_message", "hoxa3_inactive", "hoxa3_ribosomes")
)
free = cell.stock(nucleus, "available_hoxa3", U)
pair = cell.stock(nucleus, "pbx1_meis2", U)
complete = cell.stock(nucleus, "hoxa3_pbx1_meis2", U)
parts: tuple[Component, ...] = (
    # Borrow HOXA1 4 T message life, 1/(U T) loading and 1/T completion.
    tr.MessageDecay(message=message, inactive=inactive).named("hoxa3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_hoxa3"),
    degradation(free, 0.05 / T, source="Borrow 20 T HOXA1 lifetime."),
    Access(pool=free).named("hoxa3_access"),
    Access(pool=pair).named("pbx1_meis2_access"),
    # Match HOXA1 unit encounter and 2 T residence.
    CapPartner(cap=first.pbx, partner=meis2, occupied=pair, association=1 / (U * T)).named("tale_pair"),
    CapPartner(cap=pair, partner=free, occupied=complete, association=1 / (U * T)).named("hoxa3_tale"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, free, pair, complete)}
