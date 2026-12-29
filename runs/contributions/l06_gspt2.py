"""Optional GSPT2-positive pulse. Exclude this cohort from generic eRF3.
Compare l06_erf3 recruitment at equal stop occupancy. Count GSPT2 free,
paired, engaged and hydrolyzed. Once it leaves, both routes deliver
the same eRF1 intermediate. One phosphate released per bound GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_erf3 import accommodated, stop
from runs.contributions.l05_n6amt1 import both
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativeTermination(Component):
    source = (
        "Q8IYD1 RHEA:19669 PMID 15987998 human eRF3B. Borrow eRF3 "
        "1/(U T) encounter, 0.5/T dissociation and 1/T hydrolysis and "
        "departure. Assume effective GDP exchange under GTP excess and "
        "2/T common access. Closed preloaded pulse with no synthesis "
        "or turnover during redistribution."
    )
    loaded: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    stop: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    factors = share(one, capacity=limit * one, grant=proportional)
    sites = share(stop, capacity=limit * stop, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * loaded * one, per_cycle=[move(1, loaded, pair), spend(1, one)])
    unbind = cycle(rate=release * pair, per_cycle=[move(1, pair, loaded), form(1, one)])
    recognize = cycle(rate=encounter * pair * stop, per_cycle=[move(1, pair, engaged), spend(1, stop)])
    hydrolyze = cycle(rate=turnover * engaged, per_cycle=[move(1, engaged, cleaved), form(1, pi)],
                      publish_extent=True)
    depart = cycle(rate=turnover * cleaved, per_cycle=[move(1, cleaved, spent), form(1, ready)])
    renew = cycle(rate=encounter * spent * gtp, per_cycle=[move(1, spent, loaded), move(1, gtp, gdp)])


loaded, pair, engaged, cleaved, spent = (
    cell.stock(cytosol, "gspt2_" + n, U) for n in ("gtp", "gtp_etf1", "stop_gtp", "stop_gdp", "gdp")
)
parts: tuple[Component, ...] = (
    AlternativeTermination(loaded=loaded, one=both, pair=pair, stop=stop, engaged=engaged,
                           cleaved=cleaved, ready=accommodated, spent=spent, gdp=gdp, gtp=gtp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, pair, engaged, cleaved, spent)}
