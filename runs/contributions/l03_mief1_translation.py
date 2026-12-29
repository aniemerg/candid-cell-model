"""L0R8F8 PMID 30215512 and 28892042. The MIEF1 upstream ORF
supplies a matrix microprotein associated with MALSU1 on the large
subunit. The main ORF supplies an outer membrane DRP1 receptor
(Q9NQG6). Model independent starts on the same reusable message.
No fixed coupling, reinitiation mechanism or expression ratio inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l03_malsu1 import partner
from runs.contributions.l03_mief1 import free as receptor
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MicroproteinPassage(TomTransit):
    source = (
        "Assume conventional TOM entry followed by rapid matrix "
        "delivery with permissive inner transit. Use the standard "
        "pore timing. Do not infer presequence cleavage."
    )


message, inactive, upstream, main, nascent, held = (
    cell.stock(cytosol, "mief1_" + label, U)
    for label in ("mrna", "inactive", "upstream_ribosomes", "main_ribosomes", "microprotein", "tom_bound")
)
# Split a generic initiation coefficient equally. Keep the same
# effective completion times including targeting delay for MiD51.
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("mief1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=upstream, product=nascent,
                   loading=0.5 / (U * T)).named("translate_mief1_mp"),
    tr.Translation(message=message, free=tr.free, engaged=main, product=receptor,
                   loading=0.5 / (U * T)).named("translate_mid51"),
    MicroproteinPassage(pore=free, cargo=nascent, engaged=held, delivered=partner),
)
# At fixed total loading bias allocation toward the upstream ORF.
# Compare protected 39S with DRP1 recruitment. Each start reserves
# one shared ribosome and each completion yields just one product.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, upstream, main, nascent, held)}
