"""Q9Y3U8 and PMID 23636399, 32669547. Count one canonical eL36
per late pre-60S, separate from RPL36A. Resolve translation on
a stable message, import and incorporation in the eL39-limited
cohort. Assign eL36 first only as an accounting choice.

Redistribute a fraction of l05_rpl39.incomplete to waiting. Vary
RPL36 import at fixed translation input and compare eL39 capture
and downstream eL37-bound zinc. Each waiting particle already
contains one eL31 and uL15. Each capture retains one eL36 through
maturation. Include translating ribosomes in shared capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation, l05_rpl39
from runs.contributions.l05_rps3a import Es1Import
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


message, engaged, new = (cell.stock(cytosol, name, U) for name in (
    "rpl36_mrna", "rpl36_ribosomes", "new_rpl36",
))
free = cell.stock(nucleus, "nuclear_rpl36", U)
waiting = cell.stock(nucleus, "pre60s_awaiting_rpl36_rpl39", U)
parts: tuple[Component, ...] = (
    translation.Translation(message=message, free=translation.free, engaged=engaged, product=new).named("translate_rpl36"),
    Es1Import(new=new, arrived=free).named("import_rpl36"),
    Access(pool=new).named("rpl36_access"),
    degradation(new, 0.2 / T, source="Borrow eS1 free loss slower than import."),
    l05_rpl39.TunnelAssembly(free=free, incomplete=waiting, ready=l05_rpl39.incomplete).named("el36_loading"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, new, free, waiting)}
