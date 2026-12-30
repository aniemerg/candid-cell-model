"""ROPN1B occupies the AKAP3 helix and keeps the anchor from being lost.

Q9BZX4 (UniProtKB 2026_04) ROPN1B, ropporin-1B: cell projection, cilium,
flagellum; GO:0031514 located_in motile cilium (IDA, PMID:11278869);
GO:0007266 involved_in Rho protein signal transduction (TAS,
PMID:11278869). PMID:11278869 is Carr et al., J Biol Chem 2001;
276:17332-17338, the same record l01_akap3_ropn1l already implements:
ropporin and ASP bind the amphipathic helix of AKAP3 (AKAP110) through an
RII-like N-terminal domain, and helix substitutions that abolish RII
binding abolish theirs. ROPN1B is the ropporin-1 paralog of that paper's
ropporin, a distinct gene product from the ASP/ROPN1L already modeled.

The helix is the limiting site, so this module adds no second AKAP3 pool.
It imports `sheath_akap3` and the HelixOccupancy route from
runs.contributions.l01_akap3_ropn1l and puts ROPN1B dimers in as a third
guest, competing with RII-alpha and ROPN1L for the same anchor. What
another component sees: every helix that ROPN1B takes is one that cannot
hold a regulatory subunit, so ciliary `mobile_prkar2a_dimer` (owned with
its one policy by l01_akap14) stays available to axonemal AKAP14 and to
AKAP4 site A.

The distinct step deepened here is anchor persistence. Fiedler et al.,
Biol Reprod 2013; 88(2):41, report that mouse sperm lacking both R2D2
proteins ROPN1 and ROPN1L lose fibrous sheath integrity and show reduced
AKAP3, so helix occupancy is treated as protective: the first-order loss
runs on the unoccupied anchor only, and the three occupied states are
outside it. That direction is borrowed from mouse double-null sperm and is
qualitative; the paper gives no rate, and no motility or phosphorylation
result is transferred. Rho protein signal transduction is a traceable
author statement with no rhophilin partner or RhoA step demonstrated in
this record, so no connection to the cell's RhoA pools is made here.

Scope. This is the flagellar fibrous sheath cohort of l01_akap3_ropn1l and
l01_akap4, modeled in the shared `cilium` compartment; it is empty until
that cohort is supplied. No sperm phenotype or fertility outcome is
implied. Implemented and parse-checked only, not imported, compiled or
exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_akap14 import cilium
from runs.contributions.l01_akap3_ropn1l import HelixOccupancy, anchor
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ropn1bOccupancy(HelixOccupancy):
    source = (
        "PMID:11278869 gives the site and the RII-like mode of binding, no "
        "rate and no affinity ranking between ropporin, ASP and RII-alpha. "
        "Keep the inherited 1/(U T) encounter and 2 T residence unchanged, "
        "so the split of AKAP3 follows the three guests' amounts and not an "
        "invented affinity difference. One helix holds one ROPN1B dimer and "
        "never a regulatory subunit at the same time, as assumed for ASP."
    )


ropn1b = cell.stock(cilium, "flagellar_ropn1b_dimer", U)
occupied = cell.stock(cilium, "akap3_ropn1b_dimer", U)
# ROPN1B has no transcript or Translation in this cell, so one effective
# supply stands in for transcription, translation and R2D2 dimer assembly,
# and one first-order loss for retirement of the free cohort. Dimers inside
# an occupied helix are outside that loss. Supply matched to loss at a 1 U
# reference with a 4 T lifetime, following runs.methylation so that a
# supply pause is visible inside one observation window. Assumed: no
# measured ROPN1B copy number or half-life is available, and the
# hepatocyte tables in shared-cell/evidence do not cover a flagellar
# protein.
ropn1b_supply = synthesis(
    ropn1b, 0.25 * U / T,
    source="Assumed effective supply of flagellar ROPN1B dimers, translation and assembly lumped.",
)
ropn1b_loss = degradation(
    ropn1b, 0.25 / T,
    source="Assumed first-order loss of free ROPN1B. The 4 T lifetime is not a measurement.",
)
# Owned here, and the only turnover of the AKAP3 anchor: unoccupied helix
# sites are supplied and lost, occupied ones are not. This is the
# protection reported for the R2D2 proteins in mouse, with an assumed
# 4 T free-anchor lifetime and a matched supply, which leaves the
# occupancy split rather than the absolute level as the informative part.
# Guest-free decay and anchor protection are in the same owner so the two
# cannot be set inconsistently. `sheath_akap3` keeps its declaration,
# starting amount and single access policy in l01_akap3_ropn1l.
anchor_supply = synthesis(
    anchor, 0.25 * U / T,
    source="Assumed effective supply of fibrous sheath AKAP3 helix sites.",
)
anchor_loss = degradation(
    anchor, 0.25 / T,
    source=(
        "Borrowed direction from Fiedler 2013 Biol Reprod 88(2):41, reduced AKAP3 in "
        "ROPN1/ROPN1L double-null mouse sperm; the 4 T free-anchor lifetime is assumed."
    ),
)
parts: tuple[Component, ...] = (
    Ropn1bOccupancy(first=anchor, second=ropn1b, pair=occupied).named("l12_akap3_holds_ropn1b"),
    ropn1b_supply, ropn1b_loss, anchor_supply, anchor_loss,
)
# Vary ROPN1B supply at fixed ROPN1L and compare akap3_prkar2a_dimer and
# the surviving anchor. Each occupied state counts one AKAP3 and one guest.
start: dict[Stock, Quantity] = {ropn1b: 1 * U, occupied: 0 * U}

parts = (*parts, *shared_draws(ropn1b))
