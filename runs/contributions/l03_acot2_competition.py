"""MAR11745 P49753. Follow the 2E product of odd-chain VLCAD
before HADHA hydration. Combine the C16:2, C16:3, C18 and C20
reactions here so one ACOT2 site can process at most one ester
per T at saturation, independent of the number of added species.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l03_acot2 as c18, l03_c20 as c20
from runs.contributions import l03_n6_acot2 as n6, l03_n3_acot2 as n3
from runs.contributions.l03_odd_chain import c17_enoyl
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_dha import epa as epa_ester
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class LongChainCompetition(Component):
    source = (
        "Retain the previous C18 illustrative 1 U midpoint and 1/T "
        "turnover for all chains including the trans-2 monoene. Assume "
        "mutually exclusive rapid occupancy and buffered water and H+."
    )
    enzyme: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    diene: Stock = reads_amount(U)
    diene_acid: Stock = reads_amount(U)
    triene: Stock = reads_amount(U)
    triene_acid: Stock = reads_amount(U)
    monoene: Stock = reads_amount(U)
    monoene_acid: Stock = reads_amount(U)
    stearoyl: Stock = reads_amount(U)
    stearoyl_acid: Stock = reads_amount(U)
    eicosanoyl: Stock = reads_amount(U)
    eicosanoyl_acid: Stock = reads_amount(U)
    epa: Stock = reads_amount(U)
    epa_acid: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * enzyme / (1 * U + diene + triene + monoene + stearoyl + eicosanoyl + epa)
    release_epa = cycle(
        rate=_available * epa,
        per_cycle=[move(1, epa, epa_acid), form(1, coa)], publish_extent=True,
    )
    release_diene = cycle(
        rate=_available * diene,
        per_cycle=[move(1, diene, diene_acid), form(1, coa)], publish_extent=True,
    )
    release_triene = cycle(
        rate=_available * triene,
        per_cycle=[move(1, triene, triene_acid), form(1, coa)], publish_extent=True,
    )
    release_monoene = cycle(
        rate=_available * monoene,
        per_cycle=[move(1, monoene, monoene_acid), form(1, coa)], publish_extent=True,
    )
    release_stearoyl = cycle(
        rate=_available * stearoyl,
        per_cycle=[move(1, stearoyl, stearoyl_acid), form(1, coa)], publish_extent=True,
    )
    release_eicosanoyl = cycle(
        rate=_available * eicosanoyl,
        per_cycle=[move(1, eicosanoyl, eicosanoyl_acid), form(1, coa)], publish_extent=True,
    )


acid = cell.stock(matrix, "trans_2_heptadecenoate", U)
# MAR11752. DHA shortening supplies EPA. Hydrolysis diverts C20 from LCAD.
epa_acid = cell.stock(matrix, "eicosapentaenoate", U)
route = LongChainCompetition(
    epa=epa_ester, epa_acid=epa_acid,
    enzyme=c18.active, coa=c18.coa, diene=n6.c16, diene_acid=n6.acid,
    triene=n3.c16, triene_acid=n3.acid, monoene=c17_enoyl, monoene_acid=acid,
    stearoyl=c18.c18, stearoyl_acid=c18.acid, eicosanoyl=c20.c20, eicosanoyl_acid=c20.acid,
)
# C17 diversion returns CoA after ETF reduction but before NADH formation.
parts: tuple[Component, ...] = (route, Access(pool=c17_enoyl).named("trans_2_c17_access"))
start: dict[Stock, Quantity] = {acid: 0 * U}
parts += (Access(pool=epa_ester).named("matrix_epa_ester_access"),)
start[epa_acid] = 0 * U
