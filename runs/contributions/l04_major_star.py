"""CPX-26472, PMID 35705093 and PMC6386133. Recruit one SLU7
and a matched set of Cactin, FAM32A and PRKRIP1 at pre-C*-II.
Set denotes matched inventory, not a preformed trimer. Exchange
FAM192A for the C* roster with one NKAP opportunity. Assume rapid
exchange of unresolved partners. Return NKAP at ligation and
retain the PRKRIP1 allotment to DHX8 release in l04_major_p.
The other two factors cannot form new matched sets before PRKRIP1
returns, without requiring continued physical contact.

Compare equal pre-C*-I and limiting versus unit late sets for
SLU7 availability, ligation and ILS formation. Count every stage
from pre-C*-II through release in DHX8, SLU7, CDC40 and RNA totals.
Count each late set through post-catalytic P and one NKAP per C*.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_pre_star as prior
from runs.nuclear_inventory import cell, nucleus


class MajorStar(Component):
    source = "Assume two equal substeps within 1 T at unit NKAP, matching the old ligation interval."
    incoming: Stock = reads_amount(U)
    earlier: Stock = reads_amount(U)
    nkap: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    exchange = parameter(2 / (U * T), nonnegative=True)
    ligation = parameter(2 / T, nonnegative=True)
    mature = cycle(rate=exchange * incoming * nkap,
                   per_cycle=[move(1, incoming, complete), spend(1, nkap), form(1, earlier)])
    ligate = cycle(rate=ligation * complete, per_cycle=[move(1, complete, ligated), form(1, nkap)],
                   publish_extent=True)


nkap = cell.stock(nucleus, "available_nkap", U)
complete = cell.stock(nucleus, "major_c_star_slu7_step2_factors", U)
ligated = cell.stock(nucleus, "major_p_slu7_step2_factors", U)
route = MajorStar(incoming=prior.second, earlier=prior.free, nkap=nkap, complete=complete, ligated=ligated)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {nkap: 1 * U, complete: 0 * U, ligated: 0 * U}
