"""PMIDs 25074804 and 25925950. In a polarized mesenchymal pulse,
Coro1C releases inactive RAC1 from non-protrusive membrane and RCC2
limits GEF exposure. Represent the net delivery and shielding steps
without resolving ternary encounters. Restrict to preloaded cohorts.
Hepatocyte abundance and half-life (PMIDs 35579278, 29449567) do
not calibrate this local fraction or the duration of T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RacRedistribution(Component):
    source = (
        "One coronin capacity equivalent per RAC1 and one RCC2 per "
        "shielded unit. Assume 1 T capture at unit partners and 1 T "
        "transit to GEF-accessible membrane. Borrow TIAM1 capture "
        "scale for shielding and 2 T mean residence. Retain GDP and "
        "allow TIAM1 and PIX access only after release."
    )
    remote: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    transit: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    shield: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    passage = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=capture * remote * carrier,
                 per_cycle=[move(1, remote, transit), spend(1, carrier)])
    deliver = cycle(rate=passage * transit,
                    per_cycle=[move(1, transit, available), form(1, carrier)], publish_extent=True)
    protect = cycle(rate=capture * available * shield,
                    per_cycle=[move(1, available, held), spend(1, shield)])
    expose = cycle(rate=off * held, per_cycle=[move(1, held, available), form(1, shield)])


remote, carrier, transit, shield, held = (
    cell.stock(cytosol, name, U) for name in (
        "nonprotrusive_rac1_gdp", "mobile_coro1c", "coro1c_rac1_gdp",
        "available_rcc2", "rcc2_rac1_gdp",
    )
)
parts: tuple[Component, ...] = (
    RacRedistribution(remote=remote, carrier=carrier, transit=transit,
                      available=inactive, shield=shield, held=held),
    # One policy for mobile coronin 1C. l12_mical2_coro1c also draws on it.
    Access(pool=carrier).named("mobile_coro1c_access"),
)
# Vary coronin at fixed remote RAC1 and TIAM1. Compare PAK3 occupancy.
# Include remote, transit and held in GDP-RAC1 and their partners once.
start: dict[Stock, Quantity] = {s: 0 * U for s in (remote, carrier, transit, shield, held)}
