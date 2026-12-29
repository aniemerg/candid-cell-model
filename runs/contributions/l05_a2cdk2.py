"""P20248 and P24941. PMID 15199159 supports cyclin A-CDK2
phosphorylation of p27 T187 in vitro. Use the existing SKP2
client. The additional noncatalytic enhancement of ubiquitination
is unresolved. Assume rapid release of marked p27 as in l05_cdkn1b.

At fixed A2, E1 and CDK2 vary free cyclin A2 nuclear entry and
compare SKP2 tagging, FMNL2 phosphorylation and RB release. Each
pair and inhibited pair retains one cyclin and one kinase. Count
p27 across free, both cyclin-bound and tagged forms. One ATP to
ADP per client. No additional cyclin supply or loss in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_fmnl2 import cyclin
from runs.contributions.l04_cdk2 import cdk2, CyclinBinding
from runs.contributions.l05_cdkn1b import free, l09_skp2, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CyclinAAssembly(CyclinBinding):
    source = "Assume 1:1 nuclear assembly with competent CDK2 on the E1 timescale."


class CyclinAPulse(Component):
    source = (
        "Assume effective nuclear exchange of free cyclin only, "
        "optional 1/T entry and 0.5/T exit. Borrow E1-CDK2 p27 "
        "capture, escape and phosphorylation in trans. Protect "
        "occupied kinase and cyclin during this interphase pulse."
    )
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(0.1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    enter = flow(source=outer, target=inner, rate=entry * outer)
    leave = flow(source=inner, target=outer, rate=exit_rate * inner)
    inhibit = cycle(rate=capture * enzyme * inhibitor,
                    per_cycle=[move(1, inhibitor, held), spend(1, enzyme)])
    dissociate = cycle(rate=escape * held,
                       per_cycle=[move(1, held, inhibitor), form(1, enzyme)])
    transfer = cycle(rate=activity * enzyme * held * atp,
                     per_cycle=[move(1, held, client), form(1, enzyme), move(1, atp, adp)],
                     publish_extent=True)


inner, active, held = (cell.stock(nucleus, name, U) for name in (
    "free_cyclin_a2", "cyclin_a2_cdk2", "p27_cyclin_a2_cdk2",
))
route = CyclinAPulse(outer=cyclin, inner=inner, enzyme=active, inhibitor=free,
                     held=held, client=l09_skp2.client, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route, CyclinAAssembly(kinase=cdk2, cyclin=inner, active=active),
    *(Access(pool=x).named("ccna2_" + label + "_access") for x, label in (
        (cyclin, "outer"), (inner, "inner"), (active, "cdk2"), (held, "p27"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (inner, active, held)}
