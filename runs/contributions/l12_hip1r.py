"""O75146. PMID 17318189 supports cortactin SH3 binding to HIP1R
and inhibition of barbed end growth by the pair. Track a finite
pit-associated HIP1R input, with membrane and lipid recruitment
complete. Assume mutual exclusion of other cortical cortactin clients
during occupancy without requiring identical binding sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_fgd1 import scaffold
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PitCapping(Component):
    source = (
        "Assume one cortactin per HIP1R unit, 1 T encounter at unit "
        "inputs and 2 T residence as for FGD1. Count one terminal "
        "ACTB footprint and one end per cap as for CapG, with assumed "
        "4 T residence. Return footprint and intact pair together."
    )
    hip: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=binding * hip * partner,
                 per_cycle=[move(1, hip, pair), spend(1, partner)])
    split = cycle(rate=release * pair, per_cycle=[move(1, pair, hip), form(1, partner)])
    block = cycle(rate=capture * pair * end * polymer,
                  per_cycle=[move(1, pair, cap), spend(1, end), spend(1, polymer)], publish_extent=True)
    unblock = cycle(rate=off * cap,
                    per_cycle=[move(1, cap, pair), form(1, end), form(1, polymer)])


hip = cell.stock(cytosol, "pit_available_hip1r", U)
pair = cell.stock(cytosol, "hip1r_cortactin", U)
cap = cell.stock(cytosol, "hip1r_cortactin_barbed_end", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("hip1r_cortactin_access"),
    PitCapping(hip=hip, partner=scaffold, pair=pair, end=vacant, polymer=filament, cap=cap),
)
# Compare FGD1 recruitment and end growth at equal cortactin input.
# Count pair and cap in both binding partners, cap also in total ACTB.
start: dict[Stock, Quantity] = {hip: 0 * U, pair: 0 * U, cap: 0 * U}
