"""R-HSA-420598. PMID 11544254 supports V-domain trans binding
of nectin-4 to nectin-1 and cytosolic afadin binding. Borrow the
nectin-3 order, association 1/(U T), 2 T trans residence and
1 T long versus 2 T short afadin dwell as illustrative. Assume
only the long isoform captures one ACTB equivalent, released before
junction separation. Count opposing nectin-1 across the tail, both
afadin states and tether. Compare filament retention and nectin-3
capture at fixed opposing contact supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_afadin import AfadinChoice, long, short, filament
from runs.contributions.l01_nectin3 import NectinContact, opposed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NectinFourContact(NectinContact):
    source = __doc__


class NectinFourAnchor(AfadinChoice):
    source = __doc__


surface, tail, linkable, occupied, tether = (
    cell.stock(cytosol, name, U) for name in (
        "unpaired_surface_nectin4", "nectin4_tail", "nectin4_long_afadin",
        "nectin4_short_afadin", "nectin4_long_afadin_actb",
    )
)
parts: tuple[Component, ...] = (
    NectinFourContact(surface=surface, opposed=opposed, pair=tail),
    NectinFourAnchor(tail=tail, long=long, short=short, linkable=linkable,
                     occupied=occupied, polymer=filament, tether=tether),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, tail, linkable, occupied, tether)}
