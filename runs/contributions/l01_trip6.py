"""Tension-associated TRIP6 and phospho-MOB1 partition free LATS1.

Q15654. PMID 29222344 identifies vinculin-dependent junctional
TRIP6 recruitment and competition with MOB1 for LATS. Use existing
VCL-protected strong contacts as tension proxy and the T35-marked
MOB1 subset as binding competent. Assume PP6 access requires release.
Resolve assembly only, without assigning LATS catalytic activity.

Vary strong contacts at fixed TRIP6 and LATS1 and compare MOB1 reset.
Both junctional states retain all l01_vcl partners and one TRIP6.
Each LATS1 complex holds one kinase. MOB1-bound kinase retains its
partner's phosphate until dissociation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_vcl import protected
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ankrd28 import marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HippoContact(TransContact):
    source = (
        "Use equal 1/(U T) encounters and 2 T residence to isolate "
        "partner availability. Require kinase release before scaffold "
        "departure and TRIP6 release before VCL loss."
    )


free, local, lats, retained, paired = (cell.stock(cytosol, label, U) for label in (
    "free_trip6", "trip6_vcl_cdh1", "available_lats1", "lats1_trip6_vcl_cdh1", "lats1_mob1_pt35",
))
parts: tuple[Component, ...] = (
    Access(pool=protected).named("trip6_vcl_access"),
    Access(pool=local).named("junctional_trip6_access"),
    Access(pool=lats).named("lats1_access"),
    Access(pool=marked).named("mob1_pt35_access"),
    HippoContact(receptor=free, sites=protected, occupied=local).named("trip6_localization"),
    HippoContact(receptor=lats, sites=local, occupied=retained).named("trip6_lats1"),
    HippoContact(receptor=lats, sites=marked, occupied=paired).named("mob1_lats1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, local, lats, retained, paired)}
