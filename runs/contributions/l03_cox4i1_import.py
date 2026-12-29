"""P13073, PMID 23260140. Human TIMM21 links import with MITRAC.
Assume the single-pass COX4I1 precursor arrives through TOM before
the existing SORT and MPP steps. Use the same generic ribosome and
pore dwell as COX5A. No direct oxygen reduction by isolated COX4I1.
Total hepatocyte copies (Niu PMID 35579278, 11.4 million/cell) mix
assembled and free forms and cannot set precursor concentration.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_timm23_sort import cargo
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


message, engaged, precursor, outer = (
    cell.stock(cytosol, state + "_cox4i1", U)
    for state in ("mrna", "ribosome", "precursor", "tom_engaged")
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_cox4i1"),
    TomTransit(pore=free, cargo=precursor, engaged=outer,
               delivered=cargo).named("cox4i1_tom"),
)
# At fixed COX5A message and limiting TOM, raise COX4I1 message.
# Count each finished chain once before TOM, in pore, in IMS or
# downstream of SORT including YME1L1 losses. Each occupied pore
# withholds one TOM from COX5A pending IMS delivery.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, precursor, outer)}
