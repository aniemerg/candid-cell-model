"""Human-GEM 2.2.0 MAR03373 (CC BY 4.0), P09110.
Keep n-7 from the 7Z C14 structure despite the pathway label.
Compare CROT input with mature ACAA1 varied after FATP2 supply.
Through 5Z C12 to 3Z C10 release two acetyl esters, peroxide
and NADH pairs. ECI2 then bypasses one peroxide-producing step.
Assume dilute l06_c26 rates with a distal bond in each turn.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_eci2 import CisEntry, isomerase
from runs.contributions.l06_px_n7 import c14, px
from runs.contributions.l06_px_c12_to_c8 import c10_steps, turn
from runs.nuclear_inventory import cell


class DecenoylShift(CisEntry):
    source = (
        "PMID 10419495. Extrapolate human ECI2 octenoyl conversion "
        "to 3Z C10 at 1/T at unit enzyme, assuming net forward "
        "conversion under shared 2E C10 hydration."
    )


c12 = cell.stock(px.peroxisome, "cis_5_dodecenoyl_coa", U)
cis = cell.stock(px.peroxisome, "cis_3_decenoyl_coa", U)
second, i14 = turn("14_n7", c14, c12)
third, i12 = turn("12_n7", c12, cis)
parts: tuple[Component, ...] = (
    *second, *third, DecenoylShift(cis=cis, enzyme=isomerase, common=c10_steps[0]).named("px_n7_c14_decenoylshift"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c12, cis, *i14, *i12)}
