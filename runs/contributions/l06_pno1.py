"""Q9NRX1 PMID 34516797, 25851604 and 33908345. Resolve the
supply of late maturation factors. At matched NOB1 and RPS26 vary
PNO1 and follow 18S-E cleavage and newly released 40S. Count one
PNO1 and NOB1 in free sets, late and locked until return at cut.
Reuse the existing allocation and rapid exchange convention.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l05_riok1 import sets
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LateMaturationPair(CapPartner):
    source = (
        "Assume functional matching of one nucleolar PNO1 and one "
        "available NOB1 ahead of export, without requiring a soluble "
        "binary complex. Borrow reversible association 2/(U T) and "
        "dissociation 0.5/T. Available sets indexed in cytosol as in "
        "l05_riok1 with rapid nuclear return. Restrict retirement to "
        "unpaired proteins. No conversion of hepatocyte hours to T."
    )


pno1 = cell.stock(nucleus, "free_pno1", U)
nob1 = cell.stock(nucleus, "free_nob1", U)
parts: tuple[Component, ...] = (
    LateMaturationPair(cap=pno1, partner=nob1, occupied=sets),
    Access(pool=pno1).named("free_pno1_access"),
    Access(pool=nob1).named("free_nob1_access"),
    *(rule for stock in (pno1, nob1) for rule in (
        synthesis(stock, 0 * U / T, source="Optional supply in place of preassembled sets."),
        degradation(stock, 0.1 / T, source="Borrow free RIOK1 lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {pno1: 0 * U, nob1: 0 * U}
