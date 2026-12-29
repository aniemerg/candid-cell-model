"""Reserve an early pre-60S cohort lacking MRTO4, NMD3 and uL11.
DUSP12 returns MRTO4 via l05_rpl12. LSG1 and l04_ddx55 recycle
NMD3. A limiting P0 input should retain adapter after MRTO4 has
been released. Count each pre-60S once across the entire route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_ddx55 import adapter
from runs.contributions.l05_rpl12 import mrto4, precursor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class StalkPlaceholder(Component):
    source = (
        "Q9UKD2 PMIDs 20083226 and 35393574. PMC2925414 mammalian "
        "MRTO4 recycling. Assume one MRTO4 placeholder per P0 site "
        "and one NMD3 per particle. Earlier remodeling complete before "
        "adapter capture. Borrow unit-input 1/T assembly hazards from "
        "DDX55 export with transit retained in l05_rpl12. No second "
        "GTPBP4 allotment or export event."
    )
    placeholder: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    occupy = cycle(rate=association * placeholder * particle,
                   per_cycle=[move(1, particle, intermediate), spend(1, placeholder)])
    recruit = cycle(rate=association * adapter * intermediate,
                    per_cycle=[move(1, intermediate, product), spend(1, adapter)], publish_extent=True)


early = cell.stock(nucleus, "pre60s_before_mrto4_nmd3_ul11", U)
waiting = cell.stock(nucleus, "mrto4_pre60s_before_nmd3_ul11", U)
parts: tuple[Component, ...] = (
    StalkPlaceholder(placeholder=mrto4, particle=early, intermediate=waiting,
                     adapter=adapter, product=precursor),
    Access(pool=mrto4).named("mrto4_access"),
    synthesis(mrto4, 0 * U / T, source="Optional nuclear MRTO4 input alongside recycling."),
    degradation(mrto4, 0.1 / T, source="Match RPL12 free loss without converting total hepatocyte hours."),
)
start: dict[Stock, Quantity] = {early: 0 * U, waiting: 0 * U}
