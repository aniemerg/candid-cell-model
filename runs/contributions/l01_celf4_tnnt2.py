"""Q9BZC1 CELF4 and P45379 TNNT2. The state that matters is CELF4 held
on the cardiac troponin T pre-mRNA at its muscle-specific splicing
enhancer: CELF4 is the regulator, the TNNT2 pre-mRNA is the substrate,
and the response is inclusion of exon 5. Vary nuclear CELF4 and
compare the two TNNT2 message populations and the protein they supply
(l01_celf3_tnnt2), and the CELF4 left to mask the synaptophysin
message (l04_celf4), which draws on the same pool.

PMID 11158314 (Ladd 2001, Mol Cell Biol 21:1285; in vitro binding and
minigene transfection) reports that CELF proteins bound MSE-containing
cTNT RNAs and activated MSE-dependent inclusion of exon 5, and names
CUG-BP, ETR-3 and CELF4 as the more broadly expressed members whose
expression is developmentally regulated in striated muscle and brain.
CELF4 is therefore the family member this cell already has whose
cardiac presence the paper supports best. PMID 12649496 is the CELF2
and alpha-actinin result, used in l04_celf2, and PMID 14973222
concerns other CELF targets; neither is used here.

Demonstrated: MSE binding and activation of exon 5 inclusion for the
family, CELF4 included. Assumed: the rates, which are the l01_celf3_tnnt2
values unchanged, so CELF3 and CELF4 compete for one precursor on
equal terms and the split follows their amounts. The two routes reach
the same exon-5-included state, so no second protein isoform is
introduced and the limits recorded in l01_celf3_tnnt2 still hold:
one TNNT2 protein pool, with the exon 5 difference carried in the
message populations only.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_celf3_tnnt2 import EnhancerInclusion, included, precursor
from runs.contributions.l04_celf4 import free
from runs.nuclear_inventory import cell, nucleus


class CelfFourInclusion(EnhancerInclusion):
    source = (
        "PMID 11158314 gives the direction for the family, no rate. "
        "The l01_celf3_tnnt2 values unchanged: 1/(U T) capture of one "
        "precursor by one CELF4 and 1/T resolution, which returns the "
        "factor."
    )


# Owned here: the CELF4-bound precursor. The TNNT2 precursor and the
# exon-5-included state keep their owner, l01_celf3_tnnt2, and the
# precursor's one policy there (l01_tnnt2_splice_access), under which
# this capture competes with CELF3 and with basal skipping. Free CELF4
# keeps its owner, l04_celf4; it gained a second consumer here, so its
# one policy was added there.
held = cell.stock(nucleus, "tnnt2_celf4", U)
parts: tuple[Component, ...] = (
    CelfFourInclusion(factor=free, precursor=precursor, held=held,
                      product=included).named("l01_celf4_tnnt2_inclusion"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
