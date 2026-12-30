"""Q9NRX1 PMID 34516797, 25851604 and 33908345. Resolve the
supply of late maturation factors. At matched NOB1 and RPS26 vary
PNO1 and follow 18S-E cleavage and newly released 40S. Count one
PNO1 and NOB1 in free sets, late and locked until return at cut.
Reuse the existing allocation and rapid exchange convention.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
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


# NOB1 (UniProt Q9ULX3, GO:0004521) supplies the nucleus pool read by LateMaturationPair.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_nob1 = measured_lifetime("NOB1", nob1)
parts = life_nob1.renew(parts)
start.update(life_nob1.start)
expression_birth = expression_sources.replace_supply(
    parts, "NOB1", life_nob1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# PNO1 (UniProt Q9NRX1, GO:0032040) supplies the nucleus pool read by LateMaturationPair.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
life_pno1 = measured_lifetime("PNO1", pno1)
parts = life_pno1.renew(parts)
start.update(life_pno1.start)
expression_birth_pno1 = expression_sources.replace_supply(
    parts, "PNO1", life_pno1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth_pno1.parts
start.update(expression_birth_pno1.start)
