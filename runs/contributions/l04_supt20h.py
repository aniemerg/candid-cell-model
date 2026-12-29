"""doi:10.1038/s41594-021-00682-7. Human cryo-EM identifies
SUPT20H, TRRAP and the TAF9B form of SAGA. Select that composition
by supplying a matched nuclear TAF5L:TAF6L:TAF9B cohort. Build a
SUPT20H-containing scaffold allotment inclusive of TRRAP from
the same TADA2B and SGF29 resources as the TAF9 route. Commit one
of the two alternative trimers. Order and stability are assumptions.

Compare SUPT20H amounts at fixed imported TAF9 and supplied TAF9B
sets, replacing an equal l04_tada2b.rest input. Follow the
TAF9B-specific extent and TAF12 still available to TFIID. Count
one trimer per completion in l07_taf12.rest and downstream units,
where the paralogs are pooled. No new KAT2A or DUB activity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_tada2b as hat, l07_taf12 as taf, l07_taf9 as alt
from runs.contributions.l04_eny2 import GanpCompletion
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Spt20Allocation(GanpCompletion):
    source = "Assume stable 1/(U T) commitment to the remaining TRRAP-bearing set."


class Taf9bCommit(GanpCompletion):
    source = "Match TAF9 nuclear commitment 1/(U T). Count one TAF9B per imported trimer."


spt, residual, trimer = states = tuple(cell.stock(nucleus, k, U) for k in (
    "available_supt20h", "saga_tada2b_remainder_without_supt20h", "imported_taf5l_taf6l_taf9b",
))
parts: tuple[Component, ...] = (
    Spt20Allocation(partial=residual, subunit=spt, carrier=hat.rest),
    Access(pool=alt.remainder).named("saga_trimer_choice"),
    Taf9bCommit(partial=alt.remainder, subunit=trimer, carrier=taf.rest),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
