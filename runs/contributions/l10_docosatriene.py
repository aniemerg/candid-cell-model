"""Human-GEM MAR02415. At fixed FADS2 input compare FADS1 and LPCAT3
flux with and without DGLA elongation. Distinguish the 10Z,13Z,16Z
product from adrenoyl-CoA. One C20 + one C3 yields C22 + CO2, releases
one CoA and consumes two NADPH across HSD17B12 and TECR.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fads1 import dgla
from runs.contributions.l09_turnover import Access
from runs.contributions import l10_elovl5 as er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrieneExtension(er.AdrenoylFormation):
    source = (
        "Select Q9NYP7 from MAR02415 for the C20 PUFA as in the parallel "
        "C20:4 arm. Assume equal dilute activity for these C20 substrates "
        "pending human DGLA selectivity data. Borrow 1/T unit-input "
        "coefficients for all four steps. Buffer H+ and water."
    )


oxo, hydroxy, trans, product = (
    cell.stock(cytosol, name, U) for name in (
        "er_3_oxo_docosatrienoyl_n6_coa", "er_3r_hydroxy_docosatrienoyl_n6_coa",
        "er_trans2_c22_4_n6_coa", "docosatrienoyl_n6_coa",
    )
)
parts: tuple[Component, ...] = (
    TrieneExtension(elongase=er.active, reductase=er.tecr, chain=dgla, extender=er.malonyl,
                    keto=oxo, free=er.coa, co2=er.gas, trans=trans, product=product,
                    donor=er.nadph, spent=er.nadp),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=oxo, hydroxy=hydroxy,
                             enoyl=trans).named("docosatriene_middle"),
    Access(pool=dgla).named("dgla_coa_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (oxo, hydroxy, trans, product)}
