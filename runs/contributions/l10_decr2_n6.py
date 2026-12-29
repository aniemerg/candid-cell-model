"""MAR03461. Compare PECR access to NADPH and acetyl-CoA for
CRAT as a finite 4Z,8Z,11Z,14Z C20 pool enters ACOX1. Retain
the three distal bonds through DECR2 and isomerization. ACAA1
cleavage gives C18:3 (6Z,9Z,12Z) plus C2. Spend one O2, NADPH,
NAD+ and free CoA per turn, releasing peroxide, NADP+ and NADH.
No inferred exchange with ER or mitochondrial C18:3.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l01_decr2 as red
from runs.contributions.l05_eci2 import CisEntry
from runs.contributions.l06_c26 import StraightChainHydration, dbp, dh, hyd, px
from runs.nuclear_inventory import cell


class TransThreeShift(CisEntry):
    source = (
        "Q9NUI1 EC 1.3.1.124 trans-3 product. Assume pooled ECI2 "
        "capacity and l01_decr2 1/T isomerization at unit enzyme. "
        "Borrow C24:6 coefficients for proximal ACOX1 and ACAA1 "
        "chemistry and C26 middle steps with water buffered. Exact "
        "polyene rates unresolved. Use existing mature site turnover."
    )


def polyene_turn(tag, substrate, product, conjugated, three, two, hydroxy, keto):
    return (
        px.Shortening(intact=px.acox1, cut=px.processed, substrate=substrate, gas=px.oxygen,
                      trans=conjugated, oxidant=px.peroxide, thiolase=px.acaa1, oxo=keto,
                      free=px.coa, product=product, fragment=px.acetyl).named(tag + "_ends"),
        red.DieneReduction(enzyme=red.decr2, diene=conjugated, donor=red.nadph, spent=red.nadp,
                           intermediate=three).named(tag + "_reduce"),
        TransThreeShift(cis=three, enzyme=red.isomerase, common=two).named(tag + "_shift"),
        StraightChainHydration(full=dbp.active, hydratase=hyd, dehydrogenase=dh,
                               enoyl=two, hydroxy=hydroxy, keto=keto, nad=dbp.nad,
                               nadh=dbp.nadh).named(tag + "_middle"),
    )


c20, c18, conjugated, three, two, hydroxy, keto = states = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "cis_4_8_11_14_c20_coa", "gamma_linolenoyl_coa", "trans_2_cis_4_8_11_14_c20_coa",
        "trans_3_cis_8_11_14_c20_coa", "trans_2_cis_8_11_14_c20_coa",
        "hydroxy_3r_cis_8_11_14_c20_coa", "oxo_3_cis_8_11_14_c20_coa",
    )
)
parts: tuple[Component, ...] = polyene_turn("px_c20_n6", *states)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
