"""Q04727 TLE4 and Q02962 PAX2. The step behind the reported negative
effect is corepressor binding: a TLE4 tetramer takes PAX2 out of the
free pool, so the AVPR2 promoter of l01_pax2 is occupied less often.
What follows downstream is the whole of that route: fewer AVPR2
transcripts, fewer ribosomes engaged on them, less surface V2 receptor
and a smaller vasopressin-driven cyclase response. The tetramer is
withheld in turn from the AXIN2 and HES1 promoters of l04_tle4, so
beta-catenin activation and HES1 feedback there recover.

Record and reading. PMID 25631048 is the record for this signed edge
and was not read here. The step written is the documented behavior of
the Groucho/TLE corepressor family, which this cell already applies to
TLE4 for TCF antagonism and HES1: the corepressor binds a transcription
factor and keeps its promoter output down. For PAX2 the family contact
is at its octapeptide, which is the usual Groucho-binding motif of the
PAX family. Borrowed, not measured: the contact for this pair.
Assumed: 1:1 binding of one tetramer to one PAX2, both rates, and that
the bound PAX2 cannot reach the promoter.

Rates are the l07_tle1 TleContact values unchanged, 1/(U T)
association and 2 T residence, which l04_tle4 already uses for its own
promoter contacts, so the PAX2 contact and the AXIN2 and HES1 contacts
compete for one tetramer on equal terms. Not modeled: any PAX2 target
other than AVPR2, which this cell does not have, and any HDAC
recruitment to the bound pair; both are unknowns and not zeros.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pax2 import pax
from runs.contributions.l04_tle4 import tetramer
from runs.contributions.l07_tle1 import TleContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class PaxCorepression(TleContact):
    source = (
        "Family behavior, not this record, read here: a Groucho/TLE "
        "tetramer holding a PAX factor through its octapeptide. The "
        "l07_tle1 rates unchanged, 1/(U T) association and 2 T "
        "residence, as l04_tle4 uses for its promoter contacts."
    )


# Owned here: the TLE4:PAX2 pair. Free PAX2 keeps its owner, l01_pax2,
# where promoter recruitment reads it; it gained a second consumer
# here, so its one policy was added there. The TLE4 tetramer keeps its
# owner and its policy (tle4_tetramer_access in l04_tle4). The pair has
# one route out, release.
held = cell.stock(nucleus, "pax2_tle4", U)
parts: tuple[Component, ...] = (
    PaxCorepression(reader=tetramer, free=pax, bound=held).named("l01_tle4_holds_pax2"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
