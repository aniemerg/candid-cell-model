"""H3K4me2-dependent SIN3B occupancy returns K27 sites to both writers.

CPX-3322 Description supports ING-mediated methyl reading in differentiated
cells. Treat the measured H3K27ac activity of a minimal SIN3B preparation
as a proxy for a recruited ING-containing assembly. eLife 57663 Table 1,
doi:10.7554/eLife.57663, reports V/E 0.0089 and 0.0077 per minute for
45 nM Sin3B and 80 nM NuRD respectively at 100 nM H3K27ac nucleosomes
and 37 C. Borrow only their ratio to scale NuRD's 0.4/(U T) coefficient.
This is neither a kcat estimate nor a conversion between minutes and T.

A finite cohort of docking sites is optional (e.g. 0.25 U in differentiated
context). It samples the same K4me2 signal as SAGA. No assumption that
both marks occur on one tail. Recruitment alone reserves docks. K27ac
erasure reduces BRD4 and YEATS4 signal without consuming the complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_kmt2a import me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


class Sin3bOccupancy(Component):
    source = "CPX-3322. Borrow reader docking and release timescales from YEATS4."
    free: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(
        rate=association * free * sites * signal,
        per_cycle=[spend(1, free), spend(1, sites), form(1, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, sites)],
    )


class Sin3bErasure(Component):
    source = "eLife 57663 Table 1. Assume buffered water and count one acetate per hydrolysis."
    catalyst: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter((0.4 * 0.0089 / 0.0077) / (U * T), nonnegative=True)
    erase = cycle(
        rate=activity * catalyst * substrate,
        per_cycle=[spend(1, substrate), form(1, available), form(1, product)],
    )


free = cell.stock(nucleus, "free_sin3b_hdac1", U)
sites = cell.stock(nucleus, "sin3b_docks", U)
bound = cell.stock(nucleus, "recruited_sin3b_hdac1", U)
acetate = cell.stock(nucleus, "sin3b_acetate", U)
start: dict[Stock, Quantity] = {free: 0.1 * U, sites: 0 * U, bound: 0 * U, acetate: 0 * U}
occupancy = Sin3bOccupancy(free=free, sites=sites, signal=me2, bound=bound)
eraser = Sin3bErasure(catalyst=bound, substrate=acetylated, available=unmarked, product=acetate)
parts: tuple[Component, ...] = (
    synthesis(free, 0.01 * U / T, source="Match CoREST-scale free supply."),
    degradation(free, 0.1 / T, source="Assume only unbound sets turn over, lifetime 10 T."),
    RemodelerAccess(pool=free).named("sin3b_free_access"), occupancy, eraser,
)
