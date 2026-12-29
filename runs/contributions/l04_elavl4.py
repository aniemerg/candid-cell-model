"""P26378. PMID 12034726, PC12 cells and polysome decay assays:
HuD delays GAP43 decay with long poly(A) tails (at least 150 A).
Interpret the existing optional active neuronal pulse as long-tailed
when HuD is supplied. Approximate delayed onset by allowing terminal
inactivation only after dissociation. Short-tail affinity unresolved.
Assume equal protection of both methylation states without changing
their initiation rates. Compare equal nuclear pulses with and without
HuD for GAP43 output and free ribosomes. Count both occupied forms in
HuD totals and their respective template totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_gap43 as target
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


free = cell.stock(cytosol, "free_elavl4", U)
plain = cell.stock(cytosol, "hud_gap43_plain", U)
marked = cell.stock(cytosol, "hud_gap43_nm", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional neuronal HuD pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime as for GAP43."),
    Access(pool=free).named("hud_access"),
    # Borrow 2/(U T) binding, 0.5/T release and 2/T message access.
    *(part for name, message, held, coefficient in (
        ("plain", target.plain, plain, 0.5), ("nm", target.marked, marked, 1),
    ) for part in (
        Access(pool=message).named("gap43_" + name + "_access"),
        CapPartner(cap=message, partner=free, occupied=held).named("hud_bind_" + name),
        # Both forms finish on the existing shared GAP43 completion route.
        target.PlainInitiation(message=held, free=target.tr.free, engaged=target.engaged,
                               loading=coefficient / (U * T)).named("hud_load_" + name),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, plain, marked)}
