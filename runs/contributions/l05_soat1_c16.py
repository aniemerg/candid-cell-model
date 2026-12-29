"""Human-GEM MAR03632 RHEA:42793. Use SC5D/DHCR7-derived ER
sterol and the cytosolic palmitoyl-CoA supply shared with CPT1.
PMIDs 11294643 and 32433614 support a lower saturated donor rate
than oleoyl for SOAT1. Retain one sterol and one C16 chain per ester.

At fixed SOAT1 vary accessible CES1 and compare CPT1 and ELOVL6
with cholesterol sulfation. Each transfer frees CoA and hydrolysis
returns the acid. FATP2a or ACSL1 must reactivate that palmitate.
Exclude lipid droplet transfer and lysosomal uptake over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_soat1 import SterolStorage, active, cholesterol, coa
from runs.contributions.l02_ces1 import SterolEsterRelease, active as ces1
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PalmitateStorage(SterolStorage):
    source = (
        "Assume half the oleoyl coefficient and retain the 1 U sterol "
        "midpoint, Hill exponent 2 and dilute combined acyl occupancy."
    )


class PalmitateReturn(SterolEsterRelease):
    source = (
        "Extrapolate P23141 RHEA:36403 to the optional CES1-accessible "
        "fraction as in l02_ces1. Assume equal 0.5/(U T) hydrolysis "
        "under dilute ester loading, buffered water and protons."
    )


ester = cell.stock(cytosol, "er_cholesteryl_palmitate", U)
parts: tuple[Component, ...] = (
    PalmitateStorage(enzyme=active, sterol=cholesterol, donor=acyl_c, ester=ester, coa=coa,
                     activity=1 / (U * T)),
    PalmitateReturn(active=ces1, substrate=ester, sterol=cholesterol, fatty=palmitate),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
