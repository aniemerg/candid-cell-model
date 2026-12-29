"""Vary JUP during an ER pro-CDH1 pulse. Follow ANK3 capture and SFN
recruitment. Count one cadherin through either route, one respective
catenin in each pair, including all downstream anchored or nuclear forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_ank3 as surface
from runs.contributions.l07_jup import jup
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrecursorLoading(Component):
    source = (
        "Reactome R-HSA-9933194, Curtis et al 2008 human pro-CDH1 "
        "association and A431 mutually exclusive catenin binding. Assume "
        "equivalent JUP access in ER, one phosphorylated glycosylated tail "
        "per U. Assume 1/(U T) capture, 2/T beta access, 2 T effective "
        "ER exit to Golgi. Free JUP "
        "eligible for nuclear entry on same 1 T scale as CTNNB1."
    )
    precursor: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    access = share(beta, capacity=ceiling * beta, grant=proportional)
    load_beta = cycle(rate=capture * beta * precursor,
                      per_cycle=[spend(1, beta), move(1, precursor, first)])
    load_gamma = cycle(rate=capture * gamma * precursor,
                       per_cycle=[spend(1, gamma), move(1, precursor, second)])
    arrive = flow(source=first, target=delivered, rate=transit * first, publish_total=True)
    arrive_gamma = flow(source=second, target=alternative, rate=transit * second)
    enter = flow(source=gamma, target=nuclear, rate=entry * gamma)


precursor, gamma, first, second, alternative = (
    cell.stock(cytosol, name, U) for name in (
        "er_phospho_procdh1", "free_jup", "er_procdh1_ctnnb1", "er_procdh1_jup", "surface_cdh1_jup",
    )
)
golgi_beta = cell.stock(cytosol, "golgi_cdh1_ctnnb1", U)
golgi_gamma = cell.stock(cytosol, "golgi_cdh1_jup", U)
parts: tuple[Component, ...] = (
    PrecursorLoading(precursor=precursor, beta=surface.beta, gamma=gamma,
                     first=first, second=second, delivered=golgi_beta,
                     alternative=golgi_gamma, nuclear=jup),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, gamma, first, second, alternative, golgi_beta, golgi_gamma)}
