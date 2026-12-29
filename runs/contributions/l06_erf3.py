"""Move an optional ribosome pulse from translation.free into stop.
Count stop, recruited, hydrolyzed, accommodated and post in the ribosome total.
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
        "from translation and 2/T partner access. Resolve GDP-factor departure "
        "and peptide release, retaining eRF1 on post-termination ribosome."
    )
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    stop: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    hydrolyzed: Stock = reads_amount(U)
    accommodated: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(three, capacity=ceiling * three, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    # Reactome R-HSA-141691 requires a preassembled complex. Borrow
    # reversible binding from l05_n6amt1 and assume 1/(U T) stop capture.
    departure = parameter(0.5 / T, nonnegative=True)
    associate = cycle(rate=capture * one * three,
                      per_cycle=[move(1, one, pair), spend(1, three)])
    detach = cycle(rate=departure * pair, per_cycle=[move(1, pair, one), form(1, three)])
    bind = cycle(rate=capture * pair * stop,
                 per_cycle=[spend(1, pair), move(1, stop, recruited)], publish_extent=True)
    hydrolyze = cycle(rate=turnover * recruited,
                      per_cycle=[move(1, recruited, hydrolyzed), form(1, phosphate)],
                      publish_extent=True)
    # R-HSA-141671. PMC6813808 mammalian termination structures support
    # departure after hydrolysis and eRF1 accommodation. Assume 1 T for
    # departure and basal 1 T ester hydrolysis with buffered water.
    leave = parameter(1 / T, nonnegative=True)
    depart = cycle(rate=leave * hydrolyzed,
                   per_cycle=[move(1, hydrolyzed, accommodated), form(1, spent)])
    finish = cycle(rate=release * accommodated,
                   per_cycle=[move(1, accommodated, post), form(1, peptide)],
                   publish_extent=True)


stop, recruited, hydrolyzed, spent, post, peptide = (
    cell.stock(cytosol, name, U) for name in (
        "stop_80s_peptidyl_trna", "stop_erf1_erf3_gtp", "stop_erf1_erf3_gdp",
        "erf3_gdp", "post_termination_erf1_80s", "stop_released_peptide",
    )
)
pair = cell.stock(cytosol, "me_oh_erf1_erf3_gtp", U)
accommodated = cell.stock(cytosol, "stop_accommodated_erf1_80s", U)
parts: tuple[Component, ...] = (
    StopHydrolysis(one=both, three=partner, pair=pair, stop=stop, recruited=recruited, hydrolyzed=hydrolyzed,
                   accommodated=accommodated, phosphate=phosphate_c, spent=spent, post=post, peptide=peptide),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (accommodated, pair, stop, recruited, hydrolyzed, spent, post, peptide)}
