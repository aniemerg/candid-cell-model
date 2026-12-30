"""MAR06407. Choose 2E,6E C12 and preserve the distal trans
bond during hydration, oxidation and thiolysis. The trans-4 C10
product is distinct from cis-4 C10. Select the conjugated diene
route to the existing trans-3 C10 pool (DECR1 EC 1.3.1.34).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TransDieneReduction(Component):
    source = (
        "Borrow 1/(U² T) DECR1 demand for 2E,4E substrate. "
        "No cis/trans preference inferred. Buffer H+."
    )
    enzyme: Stock = reads_amount(U)
    diene: Stock = reads_amount(U)
    monoene: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # DECR1 Q16698, human apparent Km 7.7 uM for NADPH, PMID 15531764.
    # Assume 100 micromolar per U for nadph. Retain the original low-substrate slope.
    apparent_decr1_donor = parameter(0.077 * U, within=(1e-8, 100000))
    reduce = cycle(rate=(activity * enzyme * donor * diene)
                 * apparent_decr1_donor / (apparent_decr1_donor + donor),
                   per_cycle=[move(1, diene, monoene), move(1, donor, spent)], publish_extent=True)


enoyl, hydroxy, keto, monoene, diene = (
    cell.stock(matrix, name, U) for name in (
        "trans_2_6_c12_coa", "hydroxy_3s_trans_6_c12_coa", "oxo_3_trans_6_c12_coa",
        "trans_4_decenoyl_coa", "trans_2_4_decadienoyl_coa",
    )
)
# Assume MCAD accepts the C10 product. Use the existing ECI1
# conversion after reduction, with one NADPH per returned monoene.
parts: tuple[Component, ...] = (
    ref.MediumChainOxidation(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=enoyl,
                             hydroxy=hydroxy, keto=keto, oxidized=ref.nad,
                             reduced=ref.nadh).named("trans_c12_middle"),
    ref.C6Thiolysis(enzyme=ref.acaa2, c8=keto, free=ref.coa, c6=monoene,
                    c2=ref.acetyl_coa).named("acaa2_trans_c12"),
    ref.C6Entry(active=ref.mcad, donor=monoene, enoyl=diene, oxidized=ref.oxidized,
                radical=ref.radical).named("mcad_trans_c10"),
    TransDieneReduction(enzyme=red.active, diene=diene, monoene=red.three,
                        donor=red.nadph, spent=red.nadp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enoyl, hydroxy, keto, monoene, diene)}
