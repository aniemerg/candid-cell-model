"""R-HSA-420593. PMID 12759359 reports junctional recruitment
of nectin-3 by CD155 in coculture, with efficient recruitment
dependent on CD155 dimerization. Count one exposed contact on an
apposed preassembled dimer. Borrow 1 T unit capture and 2 T dwell,
with afadin on the nectin-3 side only. Assume 1 T long and 2 T
short afadin dwell and release of the actin tether before separation.
Vary opposed contacts at fixed nectin-3 to compare nectin-1 usage.
Count one opposing dimer throughout all four occupied states.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_afadin import AfadinChoice, long, short, filament
from runs.contributions.l01_nectin3 import NectinContact, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cd155NectinContact(NectinContact):
    source = __doc__


class Cd155NectinAnchor(AfadinChoice):
    source = __doc__


opposed = cell.stock(cytosol, "opposed_cd155_dimers", U)
tail, linkable, occupied, tether = (
    cell.stock(cytosol, name, U) for name in (
        "nectin3_opposed_cd155_tail", "nectin3_opposed_cd155_long_afadin",
        "nectin3_opposed_cd155_short_afadin", "nectin3_opposed_cd155_long_afadin_actb",
    )
)
parts: tuple[Component, ...] = (
    Cd155NectinContact(surface=surface, opposed=opposed, pair=tail),
    Cd155NectinAnchor(tail=tail, long=long, short=short, linkable=linkable,
                     occupied=occupied, polymer=filament, tether=tether),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (opposed, tail, linkable, occupied, tether)}
