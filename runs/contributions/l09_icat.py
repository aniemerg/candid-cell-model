"""P35222. PMID 12408824, beta-catenin/ICAT crystal structure
and TCF binding competition. In a Wnt-responsive nucleus assume
ICAT-bound CTNNB1 cannot load the existing TCF-dependent AXIN2
promoter (l07_axin2). Less AXIN2 mRNA limits mobile Axin replacement.
The same beta-catenin pool supports LEF1 at MITF in melanocytes.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_chd8 import beta
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class ICATCapture(InhibitorBinding):
    source = (
        "Assume one nuclear CTNNBIP1 per soluble CTNNB1, with "
        "1/(U T) encounter and 0.5/T release borrowed from Hic-5. "
        "Restrict to a closed cofactor pulse. Assume bound CTNNB1 "
        "is inaccessible to tagging and export until release."
    )


icat = cell.stock(nucleus, "available_ctnnbip1", U)
held = cell.stock(nucleus, "ctnnbip1_ctnnb1", U)
parts: tuple[Component, ...] = (ICATCapture(inhibitor=icat, partner=beta, bound=held),)
start: dict[Stock, Quantity] = {icat: 0 * U, held: 0 * U}
