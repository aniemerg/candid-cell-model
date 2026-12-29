"""Q9HAT0 ROPN1 (ropporin-1). The limiting thing is the AKAP3
amphipathic helix: one helix holds one guest, and ROPN1 is a third
claimant on it beside the RII-alpha dimer and ROPN1L, so raising
ROPN1 lowers both of the states l01_akap3_ropn1l tracks and, through
the RII one, leaves more mobile RII-alpha for AKAP4 site A and
axonemal AKAP14 (l01_akap4, l01_akap14).

PMID 11278869 (Carr 2001, J Biol Chem 276:17332), the paper behind
l01_akap3_ropn1l, reports ropporin and ASP binding the amphipathic
helix of AKAP3 through an RII-like amino-terminal domain, and that
helix changes which stop RII binding stop theirs. ROPN1 is the
ropporin of that pair; l01_akap3_ropn1l implemented ASP, the ROPN1L
paralog, and said the helix holds one guest at a time. This adds the
other one on the same site. The entry's own lead (flagellated sperm
motility, IBA) adds no mechanism; the helix contact is what is
supported, and no motility outcome is inferred, as in that file.

Demonstrated: binding at the RII helix. Assumed: one ROPN1 dimer per
helix and the rates, which are the l01_akap3_ropn1l values unchanged,
so the three guests compete on equal terms and the split follows
their amounts. The paper reports no affinity ordering to transfer.
Flagellar compartment, as there. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_akap14 import cilium
from runs.contributions.l01_akap3_ropn1l import HelixOccupancy, anchor
from runs.nuclear_inventory import cell


class RopporinOccupancy(HelixOccupancy):
    source = (
        "PMID 11278869 gives the shared site, no affinity ordering. "
        "The l01_akap3_ropn1l values unchanged: 1/(U T) encounter and "
        "2 T residence, the same as for ROPN1L and RII-alpha."
    )


# Owned here: mobile ROPN1 dimers and the helix state holding one. The
# AKAP3 helix keeps its owner, l01_akap3_ropn1l, and its one policy
# there (l01_sheath_akap3_access), under which this capture competes
# with the RII-alpha and ROPN1L captures. The occupied state has one
# route out, release, and carries no policy.
ropn1 = cell.stock(cilium, "flagellar_ropn1_dimer", U)
held = cell.stock(cilium, "akap3_ropn1_dimer", U)
parts: tuple[Component, ...] = (
    RopporinOccupancy(first=anchor, second=ropn1, pair=held).named("l01_akap3_holds_ropn1"),
)
start: dict[Stock, Quantity] = {ropn1: 0 * U, held: 0 * U}
