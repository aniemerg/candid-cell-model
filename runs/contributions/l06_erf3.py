"""Move an optional ribosome pulse from translation.free into stop.
Count stop, recruited, hydrolyzed and post in the ribosome total.
Compare N6AMT1 presentation at fixed eRF3-GTP with and without stop
demand. One phosphate and one GDP-bound factor per hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_n6amt1 import both, partner
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StopHydrolysis(Component):
    source = (
        "Reactome R-HSA-141673 human inference from yeast. Follow one "
        "productive eRF1/eRF3 pair per stop, restricted to the methylated "
        "and hydroxylated ETF1 cohort. Assume permissive stop recognition "
        "and short closed factor pulse. Borrow 1/T steps at unit stocks "
        "from translation and 2/T partner access. Lump GDP-factor departure "
        "and peptide release, retaining eRF1 on post-termination ribosome."
    )
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    stop: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    hydrolyzed: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(three, capacity=ceiling * three, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * one * three * stop,
                 per_cycle=[spend(1, one), spend(1, three), move(1, stop, recruited)])
    hydrolyze = cycle(rate=turnover * recruited,
                      per_cycle=[move(1, recruited, hydrolyzed), form(1, phosphate)],
                      publish_extent=True)
    finish = cycle(rate=release * hydrolyzed,
                   per_cycle=[move(1, hydrolyzed, post), form(1, peptide), form(1, spent)],
                   publish_extent=True)


stop, recruited, hydrolyzed, spent, post, peptide = (
    cell.stock(cytosol, name, U) for name in (
        "stop_80s_peptidyl_trna", "stop_erf1_erf3_gtp", "stop_erf1_erf3_gdp",
        "erf3_gdp", "post_termination_erf1_80s", "stop_released_peptide",
    )
)
parts: tuple[Component, ...] = (
    StopHydrolysis(one=both, three=partner, stop=stop, recruited=recruited, hydrolyzed=hydrolyzed,
                   phosphate=phosphate_c, spent=spent, post=post, peptide=peptide),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (stop, recruited, hydrolyzed, spent, post, peptide)}
