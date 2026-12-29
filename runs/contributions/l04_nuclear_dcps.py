"""Scavenge the residual cap after nuclear exosome hydrolysis.

R-HSA-9934763 is black-box RNA loss. Assume completed 3'-to-5'
digestion leaves a single m7GpppN equivalent. No body nucleotide
composition inferred. Human DcpS localization and cap hydrolysis
(PMC1370627) and shuttling (PMC2390800) motivate reversible access
to the same dimers as cytosolic scavenging. Pool soluble products
across the nuclear envelope with l04_dcps via rapid exchange.

Compare a capped PROMPT pulse with and without nuclear DcpS entry.
Track cap backlog, cytosolic scavenging and m7GMP. Each completed
ZC3H18 digestion yields one cap, either waiting or represented by the
nuclear scavenging extent. Count dimers in both compartments against
existing production and cytosolic removal. Assume nuclear protection.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_dcps as cyt, l04_next as disposal
from runs.nuclear_inventory import cell, nucleus


class NuclearScavenging(Component):
    source = (
        "PMC1370627. Assume import 1/T and return 0.5/T to favor nuclear "
        "residence with a 2/T access ceiling. Borrow l04_dcps saturating "
        "one-site law with half-saturation 1 U. Water buffered."
    )
    mobile: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    m7gmp: Stock = reads_amount(U)
    ndp: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    enter = flow(source=mobile, target=nuclear, rate=entry * mobile)
    leave = flow(source=nuclear, target=mobile, rate=exit_rate * nuclear)
    scavenge = cycle(
        rate=cyt.scavenge.turnover * nuclear * cap / (cap + 1 * U),
        per_cycle=[spend(1, cap), form(1, m7gmp), form(1, ndp)],
        publish_extent=True,
    )


nuclear = cell.stock(nucleus, "active_dcps_dimers", U)
route = NuclearScavenging(mobile=cyt.dcps, nuclear=nuclear, cap=disposal.remnant,
                          m7gmp=cyt.m7gmp, ndp=cyt.remnant)
parts: tuple[Component, ...] = (route,)
# Follow dimers entering from the existing initial cytosolic cohort only.
start: dict[Stock, Quantity] = {nuclear: 0 * U}
