"""R-HSA-2395314, bone collagen PMID 1237296. Pair one type I
telopeptide hydroxyallysine with one helical lysine instead of Hyl.
Follow initial condensation and spontaneous rearrangement separately.
Each initial or stable link holds one residue from each stock.

Borrow 0.25/(U T) encounter and 2/T pool access from l02_hlnl.
Reuse the l02_hlknl 1/T Amadori step and 0.25/T hydrolysis for this
lysine-bearing analog. Extra helical lysine can divert hydroxyallysine
from HLKNL and simultaneously compete with deH-LNL formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_hydroxyallysine import aldehyde
from runs.contributions.l02_hlknl import HydroxylysineAmadori
from runs.contributions.l02_lnl import lysine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BoneLysineCondensation(Component):
    source = __doc__
    tip: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    encounter = parameter(0.25 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    tips = share(tip, capacity=limit * tip, grant=proportional)
    sites = share(site, capacity=limit * site, grant=proportional)
    condense = cycle(rate=encounter * tip * site,
                     per_cycle=[move(1, tip, intermediate), spend(1, site)], publish_extent=True)


class LysineAmadori(HydroxylysineAmadori):
    source = __doc__


initial = cell.stock(cytosol, "extracellular_collagen_i_lknl_precursor", U)
stable = cell.stock(cytosol, "extracellular_collagen_i_lknl", U)
parts: tuple[Component, ...] = (
    BoneLysineCondensation(tip=aldehyde, site=lysine, intermediate=initial),
    LysineAmadori(initial=initial, stable=stable, tip=aldehyde, site=lysine),
)
start: dict[Stock, Quantity] = {initial: 0 * U, stable: 0 * U}
