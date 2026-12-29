"""MAR02802 RHEA:33652. Select the conditional peroxisomal
SLC27A2 cohort. doi:10.1152/ajpendo.00226.2010 supports hepatic
peroxisomal FATP2 activity in mouse. Human local linoleate assignment
is from GEM. Assume free acid already inside, distinct from ACSL1
substrate. Borrow pristanate dilute 0.25/(U³ T) and l06_px_n9
rates while both cis bonds remain distal to the oxidation site.
C18:2 yields C14:2 plus two acetyl-CoA, two NADH and two peroxide.
Compare PMP34 demand and CRAT supply at matched peroxisomal CoA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_px_fatp2 as local
from runs.contributions.l06_c26 import turn
from runs.nuclear_inventory import cell


class LinoleateActivation(local.MicrosomalLigation):
    source = __doc__


acid, acyl, c16, c14 = (
    cell.stock(local.peroxisome, name, U) for name in (
        "linoleate", "linoleoyl_coa", "cis_7_10_hexadecadienoyl_coa", "cis_5_8_tetradecadienoyl_coa",
    )
)
first, i18 = turn("18_2_n6", acyl, c16)
second, i16 = turn("16_2_n6", c16, c14)
parts: tuple[Component, ...] = (
    LinoleateActivation(active=local.active, acid=acid, coenzyme=local.coa, ester=acyl,
                        atp=local.atp, amp=local.local_amp, ppi=local.ppi),
    *first, *second,
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (acid, acyl, c16, c14, *i18, *i16)}
