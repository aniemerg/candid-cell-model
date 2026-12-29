"""Human-GEM MAR03618. Preserve omega-7 geometry through carboxyl
extension. C16 9Z becomes C18 11Z despite the event's 9Z product
label. PMC3520542 links hepatic ELOVL5 with cis-vaccenate in mice
and HepG2 cells. Select this isoform without excluding ELOVL6.
At equal SCD1 input compare PORCN use and matrix CPT2 delivery.
C16 plus C3 yields C18 and CO2, returning one free CoA. Two NADPH
spent per complete extension. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_elovl5 as er
from runs.contributions.l03_vaccenoyl import ester
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, cpt1, carrier, carnitine, inner
from runs.contributions.l10_palmitoleoyl import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VaccenoylFormation(er.AdrenoylFormation):
    source = (
        "Borrow l10_elovl5 unit-pool 1/T ER condensation and reduction "
        "scales for the monoene at low combined occupancy. Assume cis-11 "
        "and cis-9 C18:1 use the same reversible CPT1 and CACT coefficients."
    )


keto, hydroxy, trans, product, outer = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "er_3_oxo_cis_11_c18_coa", "er_3r_hydroxy_cis_11_c18_coa", "er_trans_2_cis_11_c18_coa",
    "cis_vaccenoyl_coa", "cis_vaccenoylcarnitine",
))
parts: tuple[Component, ...] = (
    VaccenoylFormation(elongase=er.active, reductase=er.tecr, chain=donor, extender=er.malonyl,
                       keto=keto, free=er.coa, co2=er.gas, trans=trans, product=product,
                       donor=er.nadph, spent=er.nadp),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("vaccenoyl_middle"),
    ReversiblePair(sites=cpt1, left=product, cosubstrate=carnitine,
                   right=outer, coproduct=er.coa).named("cpt1_cis_vaccenoyl"),
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_cis_vaccenoyl"),
    Access(pool=outer).named("outer_cis_vaccenoylcarnitine_access"),
    Access(pool=ester).named("matrix_cis_vaccenoylcarnitine_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
