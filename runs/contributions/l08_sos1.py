"""Q07889. Sondermann et al., Cell 119 (2004), SOS DH-PH and
catalytic domains. Ras-GTP at the allosteric site supports greater
exchange than Ras-GDP. Approximate basal GDP-supported exchange
by the existing free SOS1 rate. Resolve only the high activity
state with HRAS as effector and a distinct HRAS as substrate.
Assume bound SOS1 unavailable for EPS8L1 and NRAS while engaged.

At matched EGFR delivery and HRAS pulse compare free HRAS-GTP
and MEK2 phosphorylation with and without allosteric capture.
Include complex once in both HRAS and SOS1 balances, GTP retained
until release or hydrolysis. Each exchange releases one GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hras import on, off, gef, gtp, gdp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SosFeedback(Component):
    source = (
        "Borrow HRAS-RASA1 encounter and escape scales, and free HRAS "
        "intrinsic hydrolysis. Assume hydrolysis releases the pair and "
        "a twofold gain over free SOS1 exchange at fixed donor. Bound "
        "SOS1 protected during brief residence. Buffer water and H."
    )
    sos: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    intrinsic = parameter(0.05 / T, nonnegative=True)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    capture = cycle(rate=bind * sos * active, per_cycle=[spend(1, sos), move(1, active, pair)])
    release = cycle(rate=escape * pair, per_cycle=[form(1, sos), move(1, pair, active)])
    reset = cycle(rate=intrinsic * pair, per_cycle=[form(1, sos), move(1, pair, resting), form(1, pi)])
    exchange = cycle(rate=activity * pair * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, displaced)], publish_extent=True)


bound = cell.stock(cytosol, "allosteric_hras_gtp_sos1", U)
parts: tuple[Component, ...] = (
    SosFeedback(sos=gef, active=on, resting=off, pair=bound, donor=gtp, displaced=gdp, pi=phosphate_c),
    Access(pool=bound).named("sos1_hras_fates"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
