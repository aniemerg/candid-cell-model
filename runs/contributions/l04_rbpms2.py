"""Q6ZRY4, doi:10.1161/CIRCRESAHA.122.321728 Fig 6 and Table S7.
The SLC8A1 orthologous exon responds to RBPMS2 in human iPSC
cardiomyocytes and zebrafish hearts. Borrow direction from fish
(exclusion in the absence of Rbpms2). Restrict to an optional
cardiomyocyte precursor. Model effective inclusion commitment,
without inferring direct RNA binding or altered exchanger flux.

At fixed input compare cassette-positive export and TAP remaining
for ACTB with different RBPMS2 availability. Count one factor in
each commitment and one RNA through either export and decay route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_srrm4 as splice, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CardiacCassette(splice.NeuralChoice):
    source = "Borrow the SRRM4 1 T commitment at unit factor, 1 T processing and 1 T basal skip."


free, pre, bound, included, skipped = (
    cell.stock(nucleus, name, U) for name in (
        "available_rbpms2", "slc8a1_pre", "slc8a1_rbpms2", "slc8a1_included", "slc8a1_skipped",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("slc8a1_cassette_access"),
    CardiacCassette(precursor=pre, factor=free, bound=bound, included=included, skipped=skipped),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pre, bound, included, skipped)}
for label, precursor in (("slc8a1_included", included), ("slc8a1_skipped", skipped)):
    loaded = cell.stock(nucleus, label + "_tap", U)
    message = cell.stock(cytosol, label + "_message", U)
    inactive = cell.stock(cytosol, label + "_inactive", U)
    parts += (
        splice.export.HostDelivery(nuclear=precursor, receptor=splice.export.tap.pair,
                                   loaded=loaded, message=message).named(label + "_export"),
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_decay"),
    )
    start.update({loaded: 0 * U, message: 0 * U, inactive: 0 * U})
