"""SRSF7 (9G8, Q16629) as an optional alternative export adaptor.

PMID 11336712, mammalian and oocyte reporter experiments support
9G8-dependent export via a histone H2a element. PMID 12667464 links
SR adaptors to TAP. Extrapolate only to an illustrative competent
H2A cohort. Treat loading with 9G8 or ALY as mutually exclusive,
with immediate adaptor return after eIF4E capture. Compare matched
cleaved inputs with and without 9G8 for free TREX and H2A delivery.
Count docked and pore complexes in TAP, 9G8 and message balances.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_h2a_export as route, l04_h2a_slbp as h
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


free = cell.stock(nucleus, "free_srsf7", U)
docked = cell.stock(nucleus, "tap_srsf7_h2a", U)
pore = cell.stock(cytosol, "tap_srsf7_h2a_at_pore", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional 9G8 pulse."),
    degradation(free, 0.05 / T, source="Assume free lifetime 20 T beyond transit."),
    Access(pool=free).named("srsf7_access"),
    # Match ALY delays (1 T at unit partners) without assigning a preference.
    route.LateStemLoop(incoming=h.bare, scaffold=free, pair=h.tap.pair,
                       docked=docked, pore=pore, resident=h.resident, primed=h.primed,
                       factor=route.linker.factor, capped=route.capped).named("h2a_srsf7_export"),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U, pore: 0 * U}
