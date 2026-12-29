"""Human-GEM MAR02324. Human ELOVL1 coupling to CERS2 in
PMC2973002 motivates a second ER elongation and sphinganine
N-acylation. Retain cis-15 on the C24:1 chain. Keep d18:0/24:1
distinct from the saturated l08_fatp1_c24 dihydroceramide. Assume
accessible intermediate pools without obligatory channeling.

Compare saturated C24 acylation at matched KDSR and varying C22:1.
Condensation releases CO2 and one CoA, two reductions use two
NADPH, and transfer returns the remaining CoA. Each new lipid
retains one sphinganine and one C24:1. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_erucoyl import OleoylExtension, er, c22, active
from runs.contributions.l08_fatp1_c24 import base, cers2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NervonoylTransfer(Component):
    source = "Match dilute CERS2 transfer of C24:0 at 1/(U² T) pending relative specificity."
    synthase: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    acylate = cycle(rate=transfer * synthase * acyl * base,
                    per_cycle=[move(1, acyl, coa), move(1, base, product)], publish_extent=True)


keto, hydroxy, trans, c24, lipid = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_oxo3_monoene_c24_n9_coa", "er_hydroxy3r_monoene_c24_n9_coa",
        "er_trans2_diene_c24_n9_coa", "cis_15_tetracosenoyl_coa", "er_dihydroceramide_c24_1",
    )
)
parts: tuple[Component, ...] = (
    OleoylExtension(elongase=active, reductase=er.tecr, chain=c22,
                    extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                    trans=trans, product=c24, donor=er.nadph, spent=er.nadp).named("elovl1_c24_n9"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("elovl1_middle_c24_n9"),
    NervonoylTransfer(synthase=cers2, acyl=c24, base=base, product=lipid, coa=er.coa),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
