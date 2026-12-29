"""Human-GEM 2.2.0 MAR02270 (CC BY 4.0), Q9NZ01.
Compare KDSR sphinganine available for C24 acylation under
varying TECR and finite C21 input. Spend a malonyl and two
NADPH per new C23 ester. Release CO2 and one CoA during
condensation, a second CoA upon transfer to sphinganine.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_erucoyl import OleoylExtension, active, er
from runs.contributions.l05_nervonoyl import NervonoylTransfer, base, cers2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OddExtension(OleoylExtension):
    source = (
        "PMC2973002 human ELOVL1 on C20 and C22 motivates C21 "
        "interpolation. Use l05_erucoyl dilute 1/T per unit-input "
        "step with shared HSD17B12, HACD2 and TECR. Buffer protons "
        "and water. Retain existing TECR turnover."
    )


class OddTransfer(NervonoylTransfer):
    source = (
        "doi:10.1038/s41598-018-34286-x supports odd human ceramide "
        "chains. Interpolate CERS2 activity for C23 between C22 and "
        "C24, assuming dilute 1/(U² T) transfer as for nervonoyl."
    )


def extend(tag, enzyme, donor, keto, hydroxy, trans, product):
    return (
        OddExtension(elongase=enzyme, reductase=er.tecr, chain=donor,
                     extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                     trans=trans, product=product, donor=er.nadph, spent=er.nadp).named(tag + "_ends"),
        er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                                 oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                                 enoyl=trans).named(tag + "_middle"),
    )


c21, keto, hydroxy, trans, c23, lipid = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "heneicosanoyl_coa", "er_oxo3_c23_coa", "er_hydroxy3r_c23_coa",
        "er_trans_2_tricosenoyl_coa", "tricosanoyl_coa", "er_dihydroceramide_c23_0",
    )
)
parts: tuple[Component, ...] = (
    *extend("er_c23", active, c21, keto, hydroxy, trans, c23),
    OddTransfer(synthase=cers2, acyl=c23, base=base, product=lipid, coa=er.coa),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
