"""R-HSA-420591. PMID 16923130 reports asymmetric nectin-3
and nectin-2 trans contacts in mouse junctions. Choose nectin-3
on the shared cell and nectin-2alpha across the interface. Assume
the same tail accessibility as the nectin-1 partner, but distinguish
both contact histories through afadin binding and release. Compare
homotypic nectin-2 capture at equal opposing sites. One partner per
side, one filament unit per long-afadin tether. Borrow 1 T unit
binding, 2 T trans dwell and 1 T long versus 2 T short afadin dwell.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_afadin import AfadinChoice, long, short, filament
from runs.contributions.l01_nectin3 import NectinContact, surface
from runs.contributions.l06_nectin2_trans import opposed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NectinThreeTwoContact(NectinContact):
    source = __doc__


class NectinThreeTwoAnchor(AfadinChoice):
    source = __doc__


tail, linkable, occupied, tether = (
    cell.stock(cytosol, name, U) for name in (
        "nectin3_opposed_2a_tail", "nectin3_opposed_2a_long_afadin",
        "nectin3_opposed_2a_short_afadin", "nectin3_opposed_2a_long_afadin_actb",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=opposed).named("opposed_nectin2a_access"),
    NectinThreeTwoContact(surface=surface, opposed=opposed, pair=tail),
    NectinThreeTwoAnchor(tail=tail, long=long, short=short, linkable=linkable,
                     occupied=occupied, polymer=filament, tether=tether),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tail, linkable, occupied, tether)}
