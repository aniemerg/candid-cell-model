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
    source = "Assume two equal substeps within 1 T at unit NKAP and SRrp53, matching the old ligation interval."
    incoming: Stock = reads_amount(U)
    earlier: Stock = reads_amount(U)
    nkap: Stock = reads_amount(U)
    # PMID 15798186. HeLa extract depletion and complementation
    # support SRrp53 in step II. Assume recruitment alongside NKAP
    # and release at ligation. No direct contact inferred. Compare
    # 0.1 and 1 U for pre-C*-II residence and P delivery at matched
    # DHX8 and NKAP. Count one SRrp53 per complete C* plus free.
    rsrc1: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    exchange = parameter(2 / (U * U * T), nonnegative=True)
    ligation = parameter(2 / T, nonnegative=True)
    mature = cycle(rate=exchange * incoming * nkap * rsrc1,
                   per_cycle=[move(1, incoming, complete), spend(1, nkap), spend(1, rsrc1), form(1, earlier)])
    ligate = cycle(rate=ligation * complete, per_cycle=[move(1, complete, ligated), form(1, nkap), form(1, rsrc1)],
                   publish_extent=True)


rsrc1 = cell.stock(nucleus, "available_rsrc1", U)
nkap = cell.stock(nucleus, "available_nkap", U)
complete = cell.stock(nucleus, "major_c_star_slu7_step2_factors", U)
ligated = cell.stock(nucleus, "major_p_slu7_step2_factors", U)
route = MajorStar(rsrc1=rsrc1, incoming=prior.second, earlier=prior.free, nkap=nkap, complete=complete, ligated=ligated)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {rsrc1: 1 * U, nkap: 1 * U, complete: 0 * U, ligated: 0 * U}
