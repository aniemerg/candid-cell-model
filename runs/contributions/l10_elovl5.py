"""MAR02383 RHEA:36476. Choose ER ELOVL5 Q9NYP7 for C20:4 n-6
from FADS1 in competition with LPCAT2. Preserve four cis bonds at
7,10,13,16 after extension. Use distinct C22 stocks at all stages.
C20 + C3 gives C22 + CO2, releasing one CoA. Complete elongation
consumes two NADPH, one at each reductase. Buffer water and protons.
Stop at adrenoyl-CoA without presuming another round.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l02_hacd1 import tecr
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l12_hsd17b12 import ElongationMiddleSteps, hsd, hacd2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdrenoylFormation(Component):
    source = (
        "PMC2882734 mammalian elongation steps. Borrow l11_elovl4 "
        "condensation and l05_tecr reduction rates of 1/T at unit inputs "
        "for unsaturated substrate in the dilute limit."
    )
    elongase: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    condensation = parameter(1 / (U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(rate=condensation * elongase * chain * extender,
                   per_cycle=[move(1, chain, keto), move(1, extender, free), form(1, co2)],
                   publish_extent=True)
    finish = cycle(rate=reduction * reductase * trans * donor,
                   per_cycle=[move(1, trans, product), move(1, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "er_active_elovl5", U)
keto = cell.stock(cytosol, "er_3_oxo_adrenoyl_coa", U)
hydroxy = cell.stock(cytosol, "er_3r_hydroxy_adrenoyl_coa", U)
trans = cell.stock(cytosol, "er_trans2_c22_5_n6_coa", U)
product = cell.stock(cytosol, "adrenoyl_coa", U)
reaction = AdrenoylFormation(elongase=active, reductase=tecr, chain=acyl, extender=malonyl,
                             keto=keto, free=coa, co2=gas, trans=trans, product=product,
                             donor=nadph, spent=nadp)
middle = ElongationMiddleSteps(reductase=hsd, dehydratase=hacd2, reduced=nadph, oxidized=nadp,
                               keto=keto, hydroxy=hydroxy, enoyl=trans).named("adrenoyl_middle")
# MAR02371 is the C18 condensation owned by l10_dgla. Its C20:3
# product feeds FADS1 and thus the C20:4 substrate here. Both
# elongations use the same ELOVL5 supply and consume two NADPH each.
parts: tuple[Component, ...] = (
    reaction,
    middle,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, keto: 0 * U, hydroxy: 0 * U, trans: 0 * U, product: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_elovl5 = measured_lifetime("ELOVL5", active)
parts = life_elovl5.renew(parts)
start.update(life_elovl5.start)
