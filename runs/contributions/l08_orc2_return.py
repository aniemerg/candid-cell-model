"""Human-GEM 2.2.0 MAR06302. Choose SLC25A2, Q9BXI2.
PMID 12807890, reconstituted human ORC2, supports both basic
amino acids. Reverse l03_orc2's RHEA:70799 with monocationic
lysine and ornithine. Omit the GEM additional proton: both directions
MAR06301 and MAR06302 list inward H, so combining them verbatim
would move two protons with no net amino acid transfer.

Compare matrix AASS and OTC use when a finite cytosolic lysine
pulse encounters matrix ornithine. Subtract this extent from
l03_orc2 entry to obtain net ornithine import. Each basic amino
acid is conserved across the two compartments. Existing ORC2 supply
and loss cover both directions. SLC25A15 abundance does not set
ORC2 availability.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_orc2 import OrnithineEntry, active, inside, outside, lys_c, lysine


class OrnithineExit(OrnithineEntry):
    source = (
        "Reverse both face pairs in the ORC2 law, assuming symmetric "
        "0.4 U ornithine and 0.32 U lysine scales and equal volumes. "
        "Use only at low occupancy where independent orientation "
        "demands are small compared with the common 1/T maximum."
    )


# Inherited entry ports label the reference direction. The substrate
# ports now receive matrix ornithine and cytosolic lysine.
reverse = OrnithineExit(carrier=active, orn_c=inside, orn_m=outside, lys_c=lysine, lys_m=lys_c)
parts: tuple[Component, ...] = (reverse,)
start: dict[Stock, Quantity] = {}
