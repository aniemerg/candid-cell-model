"""PMC6771387. Human ZCCHC8 contributes to productive removal of
genomic TERC extensions. Model a pulse of those precursors arriving
before l06_terc surveillance. Assume NEXT recruits the RRP6-containing
exosome and returns a shorter unprotected form eligible for PAPD5 or
NAF1. No obligate ZCCHC8:TENT4B contact, no specified extension size
and no end-use activity of the RNA inferred.

At matched extension pulse vary assembled NEXT and follow PAPD5 tail
formation and competing PROMPT turnover. Count one RNA across these
and l06_terc states, one NEXT and one RRP6 per bound, and one removed
extension equivalent per successful trimming. Buffer helicase work
as for promoter-upstream RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_next as targeting, l06_terc as target
from runs.nuclear_inventory import cell, nucleus


class ExtensionTrimming(Component):
    source = "Assume 1 T at unit partners for recruitment and 1 T processing, as in NextTargeting."
    precursor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=capture * precursor * adaptor * nuclease,
                   per_cycle=[move(1, precursor, bound), spend(1, adaptor), spend(1, nuclease)])
    trim = cycle(rate=activity * bound,
                 per_cycle=[move(1, bound, shorter), form(1, removed), form(1, adaptor), form(1, nuclease)],
                 publish_extent=True)


precursor, bound, removed = (
    cell.stock(nucleus, name, U) for name in ("terc_extended", "terc_next_exosome", "terc_extension_products")
)
parts: tuple[Component, ...] = (
    ExtensionTrimming(precursor=precursor, adaptor=targeting.adaptor, nuclease=target.rrp6,
                      bound=bound, shorter=target.rna, removed=removed),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, bound, removed)}
