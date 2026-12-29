"""Q16270. Separate receptor occupancy from soluble IGF1 capture.

PMID 23250396 reports mutually exclusive IGF1R engagement in a
cellular context including normal cells. Select that context only.
PMID 8939990 recombinant human protein showed at least five- to
six-fold lower IGF1 affinity than IGFBP3. Assume loaded IGFBP7
cannot also dock. Leave receptor signaling and ATP accounting to
l06_igf1r. Omit internalization over this short closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l06_igf1r import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IGFBP7Contact(ProteoglycanRetention):
    source = (
        "Use IGF1 1/(U T) capture and 2 T receptor residence as "
        "proxies. Assume the IGFBP5 0.25/T release as a high-affinity "
        "reference for IGFBP3, and multiply by six for soluble binding "
        "at unchanged encounter rate. Neither is a fitted human rate."
    )


carrier, occupied, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_igfbp7", "surface_igfbp7_igf1r", "outside_igfbp7_igf1",
))
parts: tuple[Component, ...] = (
    Access(pool=carrier).named("igfbp7_access"),
    Access(pool=free).named("igf1r_access"),
    IGFBP7Contact(core=carrier, partner=free, bound=occupied, off=0.5 / T).named("igfbp7_dock"),
    IGFBP7Contact(core=carrier, partner=released, bound=loaded, off=1.5 / T).named("igfbp7_load"),
)
# Compare IRS1 marking with docking enabled versus soluble binding
# alone. Count only occupied in receptor totals, only loaded in IGF1
# totals and both in carrier totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
