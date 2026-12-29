"""MAR02206 Q15392 RHEA:13687. Select the named C27 substrate.
PMC4501332 mammalian flux comparisons motivate variable side-chain
reduction timing. Starting with 24-dehydrolathosterol from EBP, compare
SC5D entry on each side of DHCR24. Both maintain C27, but this route
consumes one NADPH before SC5D instead of after DHCR7.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_sc5d import lathosterol
from runs.contributions.l06_dhcr24 import EarlyReduction, active, nadph, nadp
from runs.contributions.l10_bloch import dehydrolathosterol


# Assume the same 1/(U² T) dilute coefficient as for desmosterol.
# l10_bloch already shares the substrate via SterolBackflux.
route = EarlyReduction(enzyme=active, substrate=dehydrolathosterol, product=lathosterol,
                       donor=nadph, spent=nadp).named("dehydrolathosterol_reduction")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
