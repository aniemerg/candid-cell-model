"""Q6ZQY3 PMID 23038267 recombinant human GADL1 with PLP
at pH 7. Aspartate and cysteine sulfinate Km 2.72 and 1.14 mM,
Vmax 1.56 and 2.31 micromol/min/mg. Use 1 mM/U like l10_gadl1,
borrowing only the turnover ratio relative to 1/T aspartate activity.
Assume one mutually exclusive active site. The existing holo stock
contains the rapid-equilibrium aspartate fraction, so only the
remaining fraction captures sulfinate. Pick association to recover
the apparent sulfinate Km at steady state with assumed 0.5/T escape.

In a GADL1-positive cohort compare CARNS1 input and FMO1 use
at matched PLP as CDO1 varies. Count PLP and sulfur in complex.
Return the holoenzyme and release one CO2 per hypotaurine.
Protons buffered. No new GADL1 or CSAD supply."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l10_gadl1 import holo, asp, gas
from runs.contributions.l02_csad import substrate, intermediate
from runs.contributions.l09_turnover import Access


class SulfinateChoice(Component):
    source = __doc__
    bound: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    half = parameter(1.14 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter((2.31 / 1.56) / T, nonnegative=True)
    _available = holo * (2.72 * U) / (2.72 * U + asp)
    bind = cycle(rate=(escape + activity) * _available * substrate / half,
                 per_cycle=[move(1, holo, bound), spend(1, substrate)])
    dissociate = cycle(rate=escape * bound,
                       per_cycle=[move(1, bound, holo), form(1, substrate)])
    release = cycle(rate=activity * bound,
                    per_cycle=[move(1, bound, holo), form(1, intermediate), form(1, gas)],
                    publish_extent=True)


bound = cell.stock(cytosol, "sulfinate_plp_gadl1", U)
reaction = SulfinateChoice(
    bound=bound,
    holo=holo,
    asp=asp,
    substrate=substrate,
    intermediate=intermediate,
    gas=gas,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=holo).named("gadl1_holo_access"),
    Access(pool=bound).named("gadl1_bound_access"),
    Access(pool=substrate).named("sulfinate_access"),
)
start: dict[Stock, Quantity] = {
    bound: 0 * U,
}
