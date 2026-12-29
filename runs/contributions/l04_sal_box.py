"""Reactome R-HSA-74987, PMID 7597036, mouse spacer recognition
transferred to human. Resolve binding before l06_ttf1 pausing.
Represent one effective TTF-I binding unit per accessible terminator.
Oligomerization and cooperativity within an array remain implicit.
Compare equal empty downstream sites at different TTF-I inputs for
paused polymerase and PTRF-dependent 47S release. Count sites and
factor in the paused complex until the loaded terminator returns.
This cohort excludes promoter T0 and implicit termination.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_ttf1 import sites
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


factor = cell.stock(nucleus, "free_ttf1_terminator_units", U)
empty = cell.stock(nucleus, "empty_downstream_sal_boxes", U)
parts: tuple[Component, ...] = (
    Access(pool=sites).named("loaded_terminator_access"),
    # Match T0 docking scale, 1 T at unit factor and 2 T residence.
    CapPartner(cap=empty, partner=factor, occupied=sites,
               association=1 / (U * T)).named("ttf1_sal_box"),
)
start: dict[Stock, Quantity] = {factor: 0 * U, empty: 0 * U}
