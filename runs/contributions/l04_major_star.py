"""CPX-26472, PMID 35705093 and PMC6386133. Recruit one SLU7
and a matched set of Cactin, FAM32A and PRKRIP1 at pre-C*-II.
Set denotes matched inventory, not a preformed trimer. Exchange
FAM192A for the C* roster with one NKAP opportunity. Assume rapid
exchange of unresolved partners. Retain late factors through a
post-catalytic state, pooling their recycling immediately before
the shared DHX8-dependent P release. No additional ATP for ligation.

Compare equal pre-C*-I and limiting versus unit late sets for
SLU7 availability, ligation and ILS formation. Count every stage
from pre-C*-II through handoff in DHX8, SLU7, CDC40 and RNA totals.
Count each late set through post-catalytic P and one NKAP per C*
or post-catalytic P, excluding the common exit state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_pre_star as prior
from runs.nuclear_inventory import cell, nucleus


class MajorStar(Component):
    source = "Assume three equal substeps within 1 T at unit NKAP, matching the old ligation interval."
    incoming: Stock = reads_amount(U)
    earlier: Stock = reads_amount(U)
    nkap: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    exchange = parameter(3 / (U * T), nonnegative=True)
    ligation = parameter(3 / T, nonnegative=True)
    release = parameter(3 / T, nonnegative=True)
    mature = cycle(rate=exchange * incoming * nkap,
                   per_cycle=[move(1, incoming, complete), spend(1, nkap), form(1, earlier)])
    ligate = flow(source=complete, target=ligated, rate=ligation * complete, publish_total=True)
    handoff = cycle(rate=release * ligated,
                    per_cycle=[move(1, ligated, product), form(1, partners), form(1, nkap)],
                    publish_extent=True)


nkap = cell.stock(nucleus, "available_nkap", U)
complete = cell.stock(nucleus, "major_c_star_slu7_step2_factors", U)
ligated = cell.stock(nucleus, "major_p_slu7_step2_factors", U)
route = MajorStar(incoming=prior.second, earlier=prior.free, nkap=nkap, complete=complete,
                  ligated=ligated, partners=prior.partners, product=prior.post.held)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {nkap: 1 * U, complete: 0 * U, ligated: 0 * U}
