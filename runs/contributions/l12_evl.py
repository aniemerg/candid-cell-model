"""Q9UI08. PMC3500527 reports preferential use of profilin-2
by EVL in actin assembly. Isolate that route in an epithelial
cohort. PMC4721544 supports Ena/VASP tetramers. Use one functional
end contact per assembled EVL unit during the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pfn2 import free, bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndExtension(Component):
    source = (
        "Borrow FMNL2 unit encounter and 4 T end residence, and "
        "1/(U T) extension on available PFN2:ACTB. Assume exchange "
        "of successive terminal units with equivalent mass and "
        "buffered nucleotide. No estimate of differential PFN1 rate."
    )
    tetramer: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    profilin: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    extension = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * tetramer * ends * polymer,
                 per_cycle=[move(1, tetramer, growing), spend(1, ends), spend(1, polymer)])
    leave = cycle(rate=off * growing,
                  per_cycle=[move(1, growing, tetramer), form(1, ends), form(1, polymer)])
    grow = cycle(rate=extension * growing * cargo,
                 per_cycle=[move(1, cargo, polymer), form(1, profilin)], publish_extent=True)


tetramer = cell.stock(cytosol, "available_evl_tetramers", U)
growing = cell.stock(cytosol, "evl_terminal_actb", U)
parts: tuple[Component, ...] = (
    EndExtension(tetramer=tetramer, ends=vacant, polymer=filament,
                 growing=growing, cargo=bound, profilin=free),
    Access(pool=bound).named("evl_pfn2_actb_access"),
)
# Vary PIP2 at equal PFN2 and compare extension with CapZ occupancy.
# Growing retains one terminal ACTB. Each addition returns one PFN2.
start: dict[Stock, Quantity] = {tetramer: 0 * U, growing: 0 * U}
