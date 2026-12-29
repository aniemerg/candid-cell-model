"""SCF assembly limits the KDM2A available for H3K36me2 removal.

Reactome R-HSA-5661114 (precursor K37 is mature H3K36), Tsukada et al.
doi:10.1038/nature04433. Use free nuclear KDM2A as active enzyme.
Exclusion during SCF residence is a partition hypothesis. Synthesis
and retirement with assembled SCF stay in l09_kdm2a. KDM4A already
catalyzes the parallel step. Do not assign activity to BCOR sets
without resolving which KDM2B isoform they contain.

At fixed me2 input compare equal KDM2A supply with different free SCF
core amounts. Tail count me3 + me2 + me1 is unchanged by this step.
DNMT3A recruitment reads remaining me2. Share carbon products with
KDM4A under the same rapid nuclear exchange and buffered O2/Fe model.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_bbox1 as carbon, l07_kdm4a as k36
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_kdm2a import receptor
from runs.nuclear_inventory import cell, nucleus


class KDM2ADemethylation(k36.K36Loss):
    source = (
        "R-HSA-5661114. Borrow KDM4A's illustrative 0.5/(U² T) "
        "to separate partitioning effects from unknown relative activity."
    )


released = cell.stock(nucleus, "kdm2a_formaldehyde", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=k36.me2).named("h3k36_me2_access"),
    KDM2ADemethylation(enzyme=receptor, substrate=k36.me2, product=k36.me1,
                       keto=carbon.keto, succinate=carbon.succinate,
                       gas=carbon.gas, released=released),
)
start: dict[Stock, Quantity] = {released: 0 * U}
