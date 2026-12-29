"""R-HSA-9929904. Cyclin A2-CDK1 keeps Mis18 sets off the centromere.

At matched vacant positions and HJURP cargo compare licensing and
CENP-A deposition in l07_mis18 with and without nuclear cyclin A2-CDK1.
A marked recruitment set cannot license a position, so fewer positions
are renewed and fewer reach the mitotic site ledger. This pairs with the
HJURP mark in l10_hjurp. Each set holds two MIS18BP1 chains. One ATP is
used per mark and the kinase is retained. Marked sets still count their
MIS18A, OIP5 and MIS18BP1. Follow the interval before phosphatase reset.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_mis18 import mis18
from runs.contributions.l10_fzr1 import FzrPhosphorylation, adp_c, atp_c, nuclear
from runs.nuclear_inventory import cell, nucleus


class LicensingExclusion(FzrPhosphorylation):
    source = (
        "Reactome R-HSA-9929904, Q6P0N0 with P20248 and P06493. "
        "Stankovic et al. 2017 Mol Cell 65:231 (PMID 28017591), human "
        "cells: a single Cdk site in M18BP1 and a cyclin A site in "
        "HJURP are together sufficient to restrict CENP-A assembly to "
        "G1, and Cdk inhibition works by keeping the factors away from "
        "the centromere. No rate or occupancy is given. "
        "Borrowed: the l10_fzr1 1/(U² T) transfer per remaining chain, "
        "as for the HJURP mark. "
        "Assumed: one effective site per MIS18BP1 chain in either "
        "order, the first mark already blocks licensing, the set stays "
        "assembled, and already licensed positions are not reversed."
    )


single = cell.stock(nucleus, "mis18_sets_one_m18bp1_mark", U)
double = cell.stock(nucleus, "mis18_sets_two_m18bp1_marks", U)
# The policy for free sets is in l07_mis18, where licensing also draws on them.
parts: tuple[Component, ...] = tuple(
    LicensingExclusion(kinase=nuclear, target=before, modified=after, available=n,
                       atp=atp_c, adp=adp_c).named(f"l10_mis18bp1_mark_{3-n}")
    for before, after, n in ((mis18, single, 2), (single, double, 1))
)
start: dict[Stock, Quantity] = {single: 0 * U, double: 0 * U}
