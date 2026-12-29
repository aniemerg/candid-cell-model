"""Compare repeated RAP2A turnover at equal SPAR recruitment and
different available PDZ-GEF1. Include encounter in both protein totals
and GDP-bound RAP2A. Each full reload/reset cycle turns one free GTP
into GDP and phosphate. Follow remaining GTP available for translation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_afdn_rap2c import gef
from runs.contributions.l01_sipa1l1 import loaded, reset
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RapReload(Component):
    source = (
        "P10114 RHEA:19669, PMID 1900290 purified RAP2 intrinsic "
        "0.005/min. Use slow 0.005/T relative to unit SPAR, without "
        "physical time calibration. PMID 10608883 PDZ-GEF1 activates "
        "Rap2. Assume local access by free competent RAPGEF2 under "
        "permissive recruitment. Borrow RAP2C recruitment and exchange "
        "times at unit substrates. GDP displacement lumped with loading."
    )
    exchange: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.005 / T, nonnegative=True)
    encounter = cycle(rate=binding * exchange * off,
                      per_cycle=[move(1, off, bound), spend(1, exchange)])
    detach = cycle(rate=departure * bound,
                   per_cycle=[move(1, bound, off), form(1, exchange)])
    load = cycle(rate=transfer * bound * donor,
                 per_cycle=[move(1, bound, on), form(1, exchange), move(1, donor, spent)],
                 publish_extent=True)
    basal = cycle(rate=hydrolysis * on, per_cycle=[move(1, on, off), form(1, pi)],
                  publish_extent=True)


encounter = cell.stock(cytosol, "rap2a_gdp_pdz_gef1", U)
parts: tuple[Component, ...] = (
    RapReload(exchange=gef, off=reset, on=loaded, bound=encounter, donor=gtp, spent=gdp, pi=phosphate_c),
    Access(pool=loaded).named("rap2a_gtp_access"),
)
start: dict[Stock, Quantity] = {encounter: 0 * U}
