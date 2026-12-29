"""TBCB:TBCE diverts resting dimer from exchange and ATAT1 capture.
After splitting count alpha-GTP on B:E and beta-GDP on A. Both chains
rejoin the existing folding route, with no new tubulin input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_tbca import tbca, held as beta
from runs.contributions.l01_tbcb import tbcb, resting, held as alpha
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_tbce import e
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SplitPair(SkaPairing):
    source = "PMID 17184771. Assume 1 T encounter at unit partners and 2 T residence for B:E."


class TubulinRecovery(Component):
    source = (
        "PMID 17184771, biochemical dimer dissociation by B:E. Model the "
        "TBCA-protected branch only, with capture coupled to splitting. "
        "Assume GDP stays on beta until exchange on A and E leaves before "
        "alpha transfer. Borrow 1 T encounters at unit partners and 4 T "
        "escape from AlphaHandoff, not measured dissociation kinetics."
    )
    pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=capture * pair * dimer * a,
                  per_cycle=[move(1, pair, ternary), spend(1, dimer), move(1, a, trapped)],
                  publish_extent=True)
    release = cycle(rate=off * ternary, per_cycle=[move(1, ternary, alpha), form(1, released)])
    reload = cycle(rate=exchange * trapped * gtp,
                   per_cycle=[move(1, trapped, beta), move(1, gtp, gdp)])


pair = cell.stock(cytosol, "tbcb_tbce", U)
ternary = cell.stock(cytosol, "tbcb_tbce_alpha_gtp", U)
trapped = cell.stock(cytosol, "tbca_beta_gdp", U)
parts: tuple[Component, ...] = (
    SplitPair(first=tbcb, second=e, pair=pair),
    TubulinRecovery(pair=pair, dimer=resting, a=tbca, ternary=ternary, trapped=trapped,
                    released=e, alpha=alpha, beta=beta, gtp=gtp, gdp=gdp),
    Access(pool=tbca).named("free_tbca_access"),
    Access(pool=tbcb).named("free_tbcb_access"),
    Access(pool=pair).named("tbcb_tbce_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, ternary: 0 * U, trapped: 0 * U}
