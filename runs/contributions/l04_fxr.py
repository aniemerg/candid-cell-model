"""Reversible retention of an unlicensed MAP1B template in the cytosol.

R03 CPX-8306 lists one each of P51114 and Q06787. FMRP-dependent
granule trapping and reporter repression in STEK cells (PMID 12417522)
motivate withholding the template from cap licensing. MAP1B is an FMRP
target (PMC10293283). Its partition specifically via the FXR1 heterodimer
is hypothetical. Count a closed cohort distinct from CYFIP1-bound FMRP.
One retained eIF4E-loaded message occupies one effective dimer site.
Exchange rates borrow the cap partner scale in U and T. No concentration
threshold, granule geometry or additional 40S sequestration is assumed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_cap as cap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranulePartition(cap.CapPartner):
    source = "CPX-8306. Capture competes for unlicensed caps through existing CapAccess."


available = cell.stock(cytosol, "fmr1_fxr1_sites", U)
held = cell.stock(cytosol, "map1b_fmr1_fxr1_held", U)
partition = GranulePartition(cap=cap.cap, partner=available, occupied=held)
parts: tuple[Component, ...] = (partition,)
# Half the CYFIP1 cohort as synthetic capacity. MAP1B remains a supplied pulse.
start: dict[Stock, Quantity] = {available: 0.5 * U, held: 0 * U}
