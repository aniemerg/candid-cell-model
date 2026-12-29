"""Q9NVR5. PMC8995097 proposes DNAAF2 as an alternative to PIH1D2
on the full-length SPAG1 platform in human airway epithelium. Resolve
this conditional alternative. Keep HEATR2 recruitment separate, with
no obligatory transfer from early foci and no assumed motor output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_dnaaf5 import spag1, dnaaf2
from runs.contributions.l12_dnaaf10 import AirwayAssembly, ring, factor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DnaafAdaptor(Component):
    source = "Borrow PIH1D2 1/(U T) pairing and 2 T residence for one SPAG1 and DNAAF2."
    scaffold: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * scaffold * partner,
                 per_cycle=[move(1, scaffold, pair), spend(1, partner)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, scaffold), form(1, partner)])


class AlternativeAirwayAssembly(AirwayAssembly):
    source = "Assume identical PIH1D2 and DNAAF2 branch kinetics and one WDR92 per ring."


pair, platform, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "spag1_dnaaf2_pair", "ruvbl_spag1_dnaaf2", "ruvbl_spag1_dnaaf2_dnaaf10",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=dnaaf2).named("free_dnaaf2_access"),
    Access(pool=pair).named("dnaaf2_spag1_access"),
    Access(pool=factor).named("free_wdr92_access"),
    DnaafAdaptor(scaffold=spag1, partner=dnaaf2, pair=pair),
    AlternativeAirwayAssembly(free=ring, adaptor=pair, platform=platform, factor=factor, occupied=occupied),
)
# Vary RUVBL supply at fixed HEATR2. Compare DNAI1 recruitment.
# All three forms contain one SPAG1 and one DNAAF2, last two one ring.
start: dict[Stock, Quantity] = {pair: 0 * U, platform: 0 * U, occupied: 0 * U}
