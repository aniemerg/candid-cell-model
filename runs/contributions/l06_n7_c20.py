"""Follow 11Z C18 to 13Z C20, then through carnitine exchange to
the matrix VLCAD route. At fixed C16:1 compare direct C18 delivery
with C20 delivery as translated ELOVL3 rises. Each extension costs
malonyl-CoA and two NADPH, releasing CO2 and CoA. CPT1 returns
another cytosolic CoA and CPT2 draws one matrix CoA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_n7_c20 import c20
from runs.contributions.l06_vaccenate import product as c18
from runs.contributions.l09_turnover import Access
from runs.contributions import l10_elovl5 as er
from runs.contributions.l10_oleoyl import ReversiblePair, cpt1, cpt2, carrier, carnitine, inner, coa
from runs.contributions.l10_pparg import enzyme
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class N7Extension(er.AdrenoylFormation):
    source = (
        "Human-GEM MAR02345 for final TECR step. PMC2973002 human "
        "membrane elongase panel supports C18 activity. Assume ELOVL3 "
        "access to the positional isomer of oleoyl-CoA. Borrow dilute "
        "ER 1/T unit-pool rates and l10_oleoyl transport coefficients "
        "for this conditional monoene route. Buffer protons and water."
    )


keto, hydroxy, trans, product, outer = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "er_3_oxo_cis_13_c20_coa", "er_3r_hydroxy_cis_13_c20_coa", "er_trans_2_cis_13_c20_coa",
    "cis_13_eicosenoyl_coa", "cis_13_eicosenoylcarnitine",
))
ester = cell.stock(matrix, "cis_13_eicosenoylcarnitine", U)
parts: tuple[Component, ...] = (
    N7Extension(elongase=enzyme, reductase=er.tecr, chain=c18, extender=er.malonyl,
                keto=keto, free=er.coa, co2=er.gas, trans=trans, product=product,
                donor=er.nadph, spent=er.nadp),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("n7_c20_middle"),
    ReversiblePair(sites=cpt1, left=product, cosubstrate=carnitine,
                   right=outer, coproduct=er.coa).named("cpt1_n7_c20"),
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_n7_c20"),
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=coa,
                   right=c20, coproduct=inner).named("cpt2_n7_c20"),
    Access(pool=c18).named("cytosolic_cis_vaccenoyl_access"),
    Access(pool=outer).named("outer_n7_c20_access"),
    Access(pool=ester).named("matrix_n7_c20_carnitine_access"),
    Access(pool=c20).named("matrix_n7_c20_coa_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stocks, ester)}
