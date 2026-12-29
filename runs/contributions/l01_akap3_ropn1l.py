"""O75969 AKAP3 and Q96C74 ROPN1L (ASP). On a flagellar fibrous sheath
cohort, vary ROPN1L at fixed AKAP3 and compare how much RII-alpha
AKAP3 retains against what is left mobile for AKAP4 site A and for
axonemal AKAP14, which draw on the same flagellar RII-alpha dimers.

PMID 11278869 (Carr 2001, J Biol Chem 276:17332, sperm proteins and
recombinant AKAP110, the older name of AKAP3): ropporin and ASP bind
the amphipathic helix of AKAP3 the way the type II regulatory
subunit does, through an RII-like amino-terminal domain, and helix
changes that stop RII binding stop theirs. Demonstrated: binding at
the RII helix. Assumed from the shared helix: one helix holds either
one RII dimer or one ROPN1L dimer and never both. No competition
assay, affinity or motility result is taken from the paper, and no
kinase output is inferred from RII placement, as in l01_akap14.

Use cilium as the flagellar compartment, as l01_akap4 does. Count
one AKAP3 in each occupied state. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_akap14 import inside as rii, cilium
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class HelixOccupancy(SkaPairing):
    source = (
        "PMID 11278869 gives the site, no rate. Borrow the AKAP14 "
        "and AKAP4 scale for both guests: 1/(U T) encounter and 2 T "
        "residence, so that the split of AKAP3 between RII-alpha "
        "and ROPN1L follows their amounts and not an invented "
        "affinity difference."
    )


# Owned here: AKAP3 helix sites, mobile ROPN1L dimers and the two
# occupied states. Mobile flagellar RII-alpha keeps its owner and its
# one policy (ciliary_rii_access in l01_akap14). Each occupied state
# and ROPN1L have one route out and carry no policy.
anchor, ropn, with_rii, with_ropn = states = tuple(cell.stock(cilium, name, U) for name in (
    "sheath_akap3", "flagellar_ropn1l_dimer", "akap3_prkar2a_dimer", "akap3_ropn1l_dimer",
))
parts: tuple[Component, ...] = (
    HelixOccupancy(first=anchor, second=rii, pair=with_rii).named("l01_akap3_holds_rii"),
    HelixOccupancy(first=anchor, second=ropn, pair=with_ropn).named("l01_akap3_holds_ropn1l"),
    Access(pool=anchor).named("l01_sheath_akap3_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
