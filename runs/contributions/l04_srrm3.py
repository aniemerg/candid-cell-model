"""PMID 35858306, PMC9303857. Retinal DYNC2H1 microexon
HsaEX0021304 and RT-PCR panel of retinal splicing regulators.
Borrow the inclusion direction of the SRRM3-responsive class.
Represent only a photoreceptor pulse with other co-regulators
permissive. Assume one SRRM3 recruitment per positive commitment,
without assigning a change in dynein motor kinetics. Compare the
exported microexon fraction and free TAP at matched input as SRRM3
varies. Count receptor on either loaded form, one RNA across all
states through clearance, and SRRM3 in bound or free.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_srrm4 as splice, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RetinalMicroexon(splice.NeuralChoice):
    source = "Borrow the SRRM4 1 T commitment at unit factor, 1 T processing and 1 T basal skip."


free, pre, bound, included, skipped = (
    cell.stock(nucleus, name, U) for name in (
        "available_srrm3", "dync2h1_pre", "dync2h1_srrm3", "dync2h1_included", "dync2h1_skipped",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("dync2h1_cassette_access"),
    RetinalMicroexon(precursor=pre, factor=free, bound=bound, included=included, skipped=skipped),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pre, bound, included, skipped)}
for label, precursor in (("dync2h1_included", included), ("dync2h1_skipped", skipped)):
    loaded = cell.stock(nucleus, label + "_tap", U)
    message = cell.stock(cytosol, label + "_message", U)
    inactive = cell.stock(cytosol, label + "_inactive", U)
    parts += (
        splice.export.HostDelivery(nuclear=precursor, receptor=splice.export.tap.pair,
                                   loaded=loaded, message=message).named(label + "_export"),
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_decay"),
    )
    start.update({loaded: 0 * U, message: 0 * U, inactive: 0 * U})

