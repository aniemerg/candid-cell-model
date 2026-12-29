"""Q8N6W0, PMID 19854948, PMC3650117. NF1 reporter and
endogenous RNA data support CELF-promoted skipping, with family
level evidence for interference with U2AF65. Resolve a supplied
neuronal pulse and assume CELF3 and CELF5 have the same effective
ability to exclude the existing U2AF heterodimer at this exon.
Other splice sites buffered, downstream protein function omitted.

Compare U2AF available to ACTB and the cassette-positive fraction
delivered by TAP at fixed NF1 RNA and varying CELF supplies.
Each commitment occupies one factor and one precursor. Both
products count toward export load. Match the opposing CD44 v5
commitments at 1 T unit-factor capture and 1 T resolution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_srrm4 as splice, translation as tr
from runs.contributions.l04_nsrp1 import V5Commitment
from runs.contributions.l04_u2af import free_u2af
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


pre, included, skipped, celf3, celf5 = (
    cell.stock(nucleus, name, U) for name in (
        "nf1_pre_23a", "nf1_with_23a", "nf1_without_23a", "available_celf3", "available_celf5",
    )
)
parts: tuple[Component, ...] = (Access(pool=pre).named("nf1_23a_access"),)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pre, included, skipped, celf3, celf5)}
for name, factor, product in (
    ("u2af", free_u2af, included), ("celf3", celf3, skipped), ("celf5", celf5, skipped),
):
    held = cell.stock(nucleus, "nf1_23a_" + name, U)
    parts += (V5Commitment(precursor=pre, factor=factor, occupied=held,
                           product=product).named("nf1_23a_" + name),)
    start[held] = 0 * U
for label, nuclear in (("nf1_with_23a", included), ("nf1_without_23a", skipped)):
    loaded = cell.stock(nucleus, label + "_tap", U)
    message = cell.stock(cytosol, label + "_message", U)
    inactive = cell.stock(cytosol, label + "_inactive", U)
    parts += (
        splice.export.HostDelivery(nuclear=nuclear, receptor=splice.export.tap.pair,
                                   loaded=loaded, message=message).named(label + "_export"),
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_decay"),
    )
    start.update({loaded: 0 * U, message: 0 * U, inactive: 0 * U})
