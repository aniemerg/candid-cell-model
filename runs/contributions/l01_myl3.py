"""Ventricular context for the existing cardiac motor cohort.

P08590 row 143050 (IDA, GO:0003785) supports binding to actin. Use
cardiac alpha-actin encounters and assume MYL3 is already incorporated
in each head. No separately synthesized free light chain or ACTB cost.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import heads, permissive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LightChainPause(Component):
    source = (
        "PMID 24857983, recombinant human ventricular light chain and "
        "alpha-actin by SPR: KD 186 nM, kon 2908 M^-1 s^-1. Model slowing "
        "as a reversible noncycling head state after transient contact. "
        "Assume sparse encounters across seven potential sites per open "
        "unit (l01_cardiac), with no persistent site or Ca reservation. "
        "Transferring isolated affinity to a tethered head is uncertain."
    )
    mobile: Stock = reads_amount(U)
    units: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    # Borrow cardiac head encounter frequency at 1 U ATP for the pause
    # hazard per exposed site. Set half occupancy at 1 U open units,
    # treating its 7 U sites as one effective KD. No absolute time fit.
    contact = parameter(0.1 / (U * T), nonnegative=True)
    resume = parameter(0.7 / T, nonnegative=True)
    # Bound competing demands from slow head retirement and pausing at
    # twice the reference pause hazard, rounded up.
    ceiling = parameter(1.5 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    pause = flow(source=mobile, target=paused, rate=contact * mobile * (7 * units))
    recover = flow(source=paused, target=mobile, rate=resume * paused, publish_total=True)


paused = cell.stock(cytosol, "myl3_paused_cardiac_heads", U)
exchange = LightChainPause(mobile=heads, units=permissive, paused=paused)
# All tracked heads start mobile. The existing supply and retirement of
# mobile heads alone change the combined head count.
parts: tuple[Component, ...] = (exchange,)
start: dict[Stock, Quantity] = {paused: 0 * U}
