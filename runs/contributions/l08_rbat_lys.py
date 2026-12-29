"""Human-GEM 2.2.0 MAR05907, P82251 and Q07837.
PMC7159911 supports human b0,+AT-rBAT assembly. PMC126296
supports exchange of basic and neutral amino acids. Use the GEM
glycine/lysine pairing as a hypothesis under inward lysine drive.
No sodium cotransport. Assume fixed voltage and rapid countercharge.

Treat the biotinidase bath as luminal in this optional epithelial
context. Compare lysine delivery to SLC25A29 and cytosolic glycine
charging after equal extracellular biocytin pulses with varied rBAT
assembly. Each net lysine gain costs one glycine returned to bath.
Count biocytin-bound lysine and matrix lysine in the balance.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_rbat_arg import RbatArginine
from runs.contributions.l03_btd import lysine as bath
from runs.contributions.l03_grin1 import glycine as released
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l11_rbat import surface


class RbatLysine(RbatArginine):
    source = (
        "Borrow the rBAT arginine exchange low-load scale 0.5/(U² T) "
        "per assembled heavy/light pair. Ignore cross-substrate saturation. "
        "Use existing paired-site supply, loss and cytosolic glycine access."
    )


route = RbatLysine(carrier=surface, outside=bath, inside=lys_c, neutral=glycine, returned=released)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
