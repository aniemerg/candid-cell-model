"""Human-GEM 2.2.0 MAR03320 (CC BY 4.0), P09110.
After ECI2, C12 uses HSD17B4 and ACAA1 directly. Follow 4Z C10
through 2E,4Z reduction as in l10_decr2_n6. Compare C8 available
to CROT at matched ECI2 and varying peroxisomal NADPH. Over two
turns spend two CoA and NAD+, one O2 and NADPH. Recover two acetyl
esters, two NADH, one peroxide and NADP+. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_c26 import StraightChainHydration, dbp, dh, hyd, px
from runs.contributions.l06_px_n6 import two
from runs.contributions.l06_px_c12_to_c8 import c10_steps
from runs.contributions.l10_decr2_n6 import TransThreeShift, red
from runs.contributions.l06_dca12 import DiacidOxidation
from runs.nuclear_inventory import cell


class ShiftedCleavage(Component):
    source = (
        "MAR03320 mature ACAA1 alternative. Reuse l06_c26 unit-input "
        "1/T dilute cleavage and domain rates through both turns, "
        "extrapolating C20 auxiliary processing to C10."
    )
    enzyme: Stock = reads_amount(U)
    oxo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * U * T), nonnegative=True)
    split = cycle(rate=cleavage * enzyme * oxo * free,
                  per_cycle=[move(1, oxo, product), move(1, free, fragment)], publish_extent=True)


class C10Oxidation(DiacidOxidation):
    source = "Use dilute l10_decr2_n6 ACOX1 rate for the single 4Z chain."


alcohol, ketone, c10, diene, three = states = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "hydroxy_3r_cis_6_c12_coa", "oxo_3_cis_6_c12_coa", "cis_4_decenoyl_coa",
        "trans_2_cis_4_c10_coa", "trans_3_decenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    StraightChainHydration(full=dbp.active, hydratase=hyd, dehydrogenase=dh,
                           enoyl=two, hydroxy=alcohol, keto=ketone, nad=dbp.nad,
                           nadh=dbp.nadh).named("px_c12_n6_middle"),
    ShiftedCleavage(enzyme=px.acaa1, oxo=ketone, free=px.coa, product=c10, fragment=px.acetyl),
    C10Oxidation(intact=px.acox1, mature=px.processed, ester=c10, enoyl=diene,
                 gas=px.oxygen, oxidant=px.peroxide),
    red.DieneReduction(enzyme=red.decr2, diene=diene, donor=red.nadph, spent=red.nadp,
                       intermediate=three).named("px_c10_n6_reduce"),
    TransThreeShift(cis=three, enzyme=red.isomerase, common=c10_steps[0]).named("px_c10_n6_shift"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
