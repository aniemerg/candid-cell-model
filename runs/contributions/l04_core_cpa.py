"""R-HSA-9770123, PMIDs 19217410 and 31810758. One CFIm, CPSF,
CstF hexamer and SYMPK per nuclear core. Assume symplekin capture
precedes peripheral assembly. Exclude the SSU72-associated SYMPK
fraction. CF II joins the substrate-bound core separately. Occupancy
limits free CFIm for distal PAS choice and CPSF for intronless cargo.
Count each core in all four component totals, including on FOS RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cpsf6 as factors, l04_cstf as stimulator
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CoreAssembly(Component):
    source = (
        "Assume 1 T capture per step at unit partners and 2 T residence "
        "as for CPSF. Hepatocyte half-lives (PMID 29449567) do not "
        "define nuclear subassembly lifetimes. Close the scaffold pool."
    )
    cpsf: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cfim: Stock = reads_amount(U)
    cstf: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=association * cpsf * scaffold,
                    per_cycle=[spend(1, cpsf), spend(1, scaffold), form(1, pair)])
    detach = cycle(rate=off * pair,
                   per_cycle=[spend(1, pair), form(1, cpsf), form(1, scaffold)])
    assemble = cycle(rate=recruitment * pair * cfim * cstf,
                     per_cycle=[move(1, pair, core), spend(1, cfim), spend(1, cstf)],
                     publish_extent=True)
    split = cycle(rate=off * core, per_cycle=[move(1, core, pair), form(1, cfim), form(1, cstf)])


scaffold = cell.stock(nucleus, "available_sympk", U)
pair = cell.stock(nucleus, "sympk_cpsf", U)
core = cell.stock(nucleus, "core_cpa", U)
parts: tuple[Component, ...] = (
    CoreAssembly(cpsf=factors.complete, scaffold=scaffold, pair=pair, cfim=factors.cfim,
                 cstf=stimulator.hexamer, core=core),
    Access(pool=pair).named("sympk_cpsf_access"),
    Access(pool=core).named("core_cpa_access"),
)
start: dict[Stock, Quantity] = {scaffold: 1 * U, pair: 0 * U, core: 0 * U}
