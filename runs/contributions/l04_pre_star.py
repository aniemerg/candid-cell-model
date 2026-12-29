"""CPX-26465. Human structures PMID 35705093 place FAM192A
(PSME3IP1) and PRP22 (DHX8) on pre-C*-I before SLU7 recruitment.
Treat other roster members as carried by the incoming stage. Resolve
half of pre-C*-I opportunities with explicit docking. Assume rapid
pre-C*-II progression after SLU7 capture, releasing FAM192A at
ligation. Retain DHX8 to the existing P release without a second
helicase capture or ATP charge. The remainder uses implicit early
factors and late DHX8 recruitment.

Compare matched DHX8 and limiting versus unit FAM192A for free
SLU7 and DHX8-mediated junction delivery. Count each intermediate
in CDC40, DHX8 and FAM192A totals. The shared P stock holds DHX8,
CDC40 and SLU7. Each complete complex carries one junction opportunity.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions import l04_dhx8 as post, l12_dhx38 as prior
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class PreStarDocking(Component):
    source = "Assume 1 T capture and 1 T ligation at unit partners as for existing pre-C* progression."
    direct: Flow = reads_flow(U / T)
    first: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    slu7: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    resolved = parameter(0.5, within=(0, 1))
    capture = parameter(1 / (U * U * T), nonnegative=True)
    ligation = parameter(1 / (U * T), nonnegative=True)
    redirect = control(target=direct, replace=(1 - resolved) * direct.baseline)
    dock = cycle(rate=resolved * capture * first * factor * helicase,
                 per_cycle=[move(1, first, complete), spend(1, factor), spend(1, helicase)])
    ligate = cycle(rate=ligation * complete * slu7,
                   per_cycle=[move(1, complete, product), spend(1, slu7), form(1, factor)],
                   publish_extent=True)


free = cell.stock(nucleus, "available_fam192a", U)
complete = cell.stock(nucleus, "major_pre_c_star_i_fam192a_dhx8", U)
route = PreStarDocking(direct=prior.processing.stabilize, first=prior.first, factor=free,
                       helicase=post.active, complete=complete, slu7=post.slu7, product=post.held)
parts: tuple[Component, ...] = (
    Access(pool=prior.first).named("major_pre_star_access"),
    Access(pool=post.slu7).named("slu7_pre_star_access"),
    route,
)
start: dict[Stock, Quantity] = {free: 1 * U, complete: 0 * U}
