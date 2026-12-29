"""R-HSA-8944265. PMC4162165 identifies the mixed NC1 hexamer
in aorta. Use 112 and 556 for compositions of alpha121 and alpha565.
Input mature ER chains. Borrow alpha556 folding scale and alpha345
dispatch and homotypic pairing. PMID 32554938 supports COPII use for
alpha1(IV) in human cells. Assume mixed and homotypic encounters have
equal initial 112 demand at unit protomer stocks, with chloride buffered.
Omit covalent stabilization. Count two 112 protomers per self pair,
one 112 and one 556 per mixed pair. Both routes draw on shared coat.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l03_collagen_iv as iv, l11_copii as coat
from runs.contributions.l02_col4a6 import secreted as other


class Alpha112(Component):
    source = __doc__
    a1: Stock = reads_amount(U)
    a2: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * a1 * a1 * a2,
                     per_cycle=[spend(2, a1), spend(1, a2), form(1, trimer)], publish_extent=True)


class Alpha112Junction(iv.NC1Junction):
    source = __doc__


class MixedNC1(Component):
    source = __doc__
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(first, capacity=limit * first, grant=proportional)
    pair = cycle(rate=association * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, joined)], publish_extent=True)


a1, a2, trimer, loaded, outbound, golgi, secreted, paired, mixed = states = tuple(
    iv.collagen(label) for label in (
        "er_alpha1", "er_alpha2", "er_112", "copii_112", "outbound_112", "golgi_112",
        "secreted_112", "nc1_pairs_112", "nc1_pairs_112_556",
    )
)
parts: tuple[Component, ...] = (
    Alpha112(a1=a1, a2=a2, trimer=trimer),
    coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("collagen_112_export"),
    Alpha112Junction(golgi=golgi, secreted=secreted, paired=paired),
    MixedNC1(first=secreted, second=other, joined=mixed),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
