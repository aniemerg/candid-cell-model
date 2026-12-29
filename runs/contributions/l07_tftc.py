"""Partition existing KAT2A activity between two recruitment contexts.

CPX-903 notes substantial overlap and possible identity with SAGA.
PMID 10373431 found hGCN5 in TFTC with nucleosomal acetylation activity.
Use a reversible TAF-engaged state of the existing enzyme, without adding
a second supply. PMC4661412 discusses in vitro human SAGA preference
for H3K14 on peptides. Use K14 as the representative output of this
context and K9 for the existing branch. Neither specificity is exclusive.

Give 0.5 U optional TAF docking capacity together with a finite SAGA
acetyl-CoA pulse and PCAF. Both K9 writers and K14 use one donor pool.
K14 acetylation can divert donor even after K9 sites are exhausted.
Only returned enzyme is available for existing free KAT2A turnover.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_saga as s
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TftcPartition(Component):
    source = "CPX-903. One functional TAF contact per KAT2A unit, on reader exchange scales."
    free: Stock = reads_amount(U)
    taf: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(
        rate=association * free * taf,
        per_cycle=[spend(1, free), spend(1, taf), form(1, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, taf)],
    )


class K14Transfer(Component):
    source = "PMC4661412. Assume the basal K9 scale without an additional SGF29 enhancement."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(
        rate=activity * enzyme * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, product), form(1, coa)],
        publish_extent=True,
    )


taf = cell.stock(nucleus, "tftc_taf_docks", U)
bound = cell.stock(nucleus, "tftc_engaged_kat2a", U)
k14_free = cell.stock(nucleus, "h3k14_free", U)
k14_ac = cell.stock(nucleus, "h3k14_ac", U)
start: dict[Stock, Quantity] = {taf: 0 * U, bound: 0 * U, k14_free: 4 * U, k14_ac: 0 * U}
partition = TftcPartition(free=s.saga, taf=taf, bound=bound)
writer = K14Transfer(
    enzyme=bound, donor=s.acetyl_coa, acceptor=k14_free, product=k14_ac, coa=s.coa,
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=s.saga).named("kat2a_access"), partition, writer,
)
