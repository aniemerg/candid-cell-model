"""Human-GEM 2.2.0 MAR03315 (CC BY 4.0), PMID 10407780.
Select mature ACAA1 at fixed HSD17B4. Compare C14 ketone
retention and CRAT substrate formation after FATP2 input.
Each turn adds one acetyl-CoA, one peroxide and one NADH.
Borrow l05_px_linoleate dilute rates with both cis bonds distal.
Extrapolate human ECI2 cis-3 shift (PMID 10419495) to C12:2
retaining 6Z, without charging another oxygen or NADPH.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_eci2 import CisEntry, isomerase
from runs.contributions.l05_px_linoleate import c14
from runs.contributions.l06_c26 import px, turn
from runs.nuclear_inventory import cell


class DieneShift(CisEntry):
    source = __doc__


c12 = cell.stock(px.peroxisome, "cis_3_6_dodecadienoyl_coa", U)
two = cell.stock(px.peroxisome, "trans_2_cis_6_c12_coa", U)
third, i14 = turn("14_2_n6", c14, c12)
parts: tuple[Component, ...] = (
    *third, DieneShift(cis=c12, enzyme=isomerase, common=two),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c12, two, *i14)}
