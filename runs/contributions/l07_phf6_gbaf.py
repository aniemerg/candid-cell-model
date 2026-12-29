"""Allocate free nucleoplasmic PHF6 between NuRD and GBAF.

R-HSA-9988507 and PMID 39181868 Fig 5c. Use co-isolation of ncBAF
subunits as motivation for optional association only. Transfer to
intact GBAF in normal nuclei is hypothetical. No direct partner,
transcriptional acceleration or change of acetyl selectivity inferred.
PBRM1 half-lives do not calibrate the selected ncBAF variant.

At equal nucleoplasmic PHF6 and NuRD compare absent and 1/(U T)
capture. Follow PHF6:NuRD and GBAF partition toward PBAF. Bound
GBAF retains ordinary opening with the same implicit ATP convention,
but must release PHF6 before exchanging its core. Count one PHF6 and
one GBAF in each held unit. Keep turnover with free GBAF.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import gbaf
from runs.contributions.l07_phf6_nurd import free
from runs.nuclear_inventory import acetylated, brd4_bound, cell, nucleus


class Phf6Association(NucleosomeContact):
    source = "PMID 39181868. Conditional nuclear encounter and borrowed 2 T reader dwell."


class Phf6Opening(ac.Opening):
    source = "Assume unchanged GBAF rate, H3K27ac dependence and BRD4 aid."


held = cell.stock(nucleus, "phf6_gbaf", U)
contact = Phf6Association(reader=free, free=gbaf, bound=held, association=0 / (U * T))
start: dict[Stock, Quantity] = {held: 0 * U}
parts: tuple[Component, ...] = (
    contact,
    Phf6Opening(enzyme=held, acetyl=acetylated, recruited=brd4_bound,
                closed=ac.closed, opened=ac.opened),
)
