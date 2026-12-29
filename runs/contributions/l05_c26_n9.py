"""MAR02332. PMC3934736 supports ELOVL1 elongation of
monounsaturated C20-C24 donors. Preserve the cis-15 bond as
cis-17 after elongation. Count one malonyl plus C24 as C26
and CO2. One free CoA returns and two NADPH become NADP+.
Use dilute rates as for preceding C24 step (1 T at unit stocks).
At equal erucoyl input compare CERS2 substrate and C24:1
dihydroceramide formation under limited malonyl availability.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_nervonoyl import OleoylExtension, active, c24, er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


keto, hydroxy, trans, c26 = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_oxo3_monoene_c26_n9_coa", "er_hydroxy3r_monoene_c26_n9_coa",
        "er_trans2_diene_c26_n9_coa", "cis_17_hexacosenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=c24).named("er_nervonoyl_access"),
    OleoylExtension(elongase=active, reductase=er.tecr, chain=c24,
                    extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                    trans=trans, product=c26, donor=er.nadph, spent=er.nadp).named("elovl1_c26_n9"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("elovl1_middle_c26_n9"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
