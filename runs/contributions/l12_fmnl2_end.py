"""Q96PY5 and PMID 22608513. CDC42 regulation and elongation
of preexisting ends by myristoylated FMNL2. Select l01_fmnl2
unmarked units as competent dimers and l12_capg end positions
as available branch ends. Compare CapG occupancy and S1016 marking
at fixed CDC42 input. Both recruited states hold one FMNL2 unit
and one accessible GTP-CDC42. Growing additionally holds one end
and one terminal ACTB. Added ACTB enters the exposed filament.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_fmnl2 import plain
from runs.contributions.l11_fgd5 import gtp as active
from runs.contributions.l12_capg import vacant, filament, actb_protein
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BarbedGrowth(Component):
    source = (
        "Assume one activating GTPase per functional dimer with "
        "release before hydrolysis. Borrow CapG unit capture and "
        "4 T end residence. Assume 1/(U T) elongation with buffered "
        "profilin and nucleotide, twice the DIAPH2 reference rate."
    )
    free: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    extend = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=on * free * switch,
                 per_cycle=[move(1, free, recruited), spend(1, switch)])
    leave = cycle(rate=off * recruited, per_cycle=[move(1, recruited, free), form(1, switch)])
    attach = cycle(rate=capture * recruited * end * polymer,
                   per_cycle=[move(1, recruited, growing), spend(1, end), spend(1, polymer)])
    detach = cycle(rate=release * growing,
                   per_cycle=[move(1, growing, recruited), form(1, end), form(1, polymer)])
    elongate = flow(source=monomer, target=polymer, rate=extend * growing * monomer, publish_total=True)


recruited = cell.stock(cytosol, "cdc42_fmnl2", U)
growing = cell.stock(cytosol, "cdc42_fmnl2_terminal_actb", U)
parts: tuple[Component, ...] = (
    BarbedGrowth(free=plain, switch=active, recruited=recruited, end=vacant,
                 polymer=filament, growing=growing, monomer=actb_protein),
    Access(pool=plain).named("fmnl2_unmarked_access"),
    Access(pool=recruited).named("cdc42_fmnl2_access"),
)
start: dict[Stock, Quantity] = {recruited: 0 * U, growing: 0 * U}
