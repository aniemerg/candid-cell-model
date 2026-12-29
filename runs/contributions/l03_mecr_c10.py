"""Human-GEM MAR02187 RHEA:44961 and R-HSA-8952873.
Q9BV79 accepts trans-2-decenoyl-CoA in vitro (PMID 12654921).
Keep distinct from DECR1 reduction of the diene. The ECI1 return
component owns allocation of the shared trans-2 monoene.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_c10 import c10, enoyl
from runs.contributions.l03_mecr_c6 import CoaEnoylReduction, mecr, nadph, nadp


class DecanoylReturn(CoaEnoylReduction):
    source = (
        "Assume dilute demand on the existing MECR dimer as for "
        "the C6 thioester. Vary exposure independently from zero. "
        "Ignore the proton cost at fixed pH."
    )


route = DecanoylReturn(enzyme=mecr, substrate=enoyl, saturated=c10, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (route,)
# At matched diene supply compare fraction 0 and 0.1. A complete
# DECR1, ECI1 and MECR passage retains C10 and CoA and oxidizes
# two NADPH. Decanoyl-CoA can re-enter MCAD.
start: dict[Stock, Quantity] = {}
