"""PMID 14744933, myoblast data. MYBBP1A can repress
PGC-1alpha without eviction from chromatin. Apply this to the
modeled NRF1 promoter as an illustrative respiratory target.
Assume AMPK marks are compatible with capture. Exclude the
separate p38-modified pool. No inference about other PGC clients.
Occupancy suspends transcription and factor return until release.

Compare NRF1 renewal and downstream TFAM promoter recruitment
at matched initial coactivator while varying available nuclear
MYBBP1A. Count one promoter and one active-form coactivator in
the retained state, including its two phosphates. Closed reader
input with 1 T capture at unit partner and 2 T assumed residence.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_nrf1 import bound
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


free = cell.stock(nucleus, "available_mybbp1a", U)
retained = cell.stock(nucleus, "nrf1_pgc1a_mybbp1a", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("nrf1_pgc1a_access"),
    CapPartner(cap=bound, partner=free, occupied=retained,
               association=1 / (U * T)).named("mybbp1a_repression"),
)
start: dict[Stock, Quantity] = {free: 0 * U, retained: 0 * U}
