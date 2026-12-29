"""SERPINB13 traps cathepsin K in competition with cathepsin L.

Reactome R-HSA-8938121 (release 99): SERPINB13 binds CTSK and
inhibits it. Jayakumar et al. 2003 (Arch Biochem Biophys 409:367,
PMID 12504904), recombinant proteins: headpin (SERPINB13) inhibits
cathepsins K and L and not seven serine proteinases, forms
SDS-stable complexes with both and is cleaved near P1-P1' by them.
Measured second-order rate constants: 5.1 +/- 0.6 x 10^4 M^-1 s^-1
for cathepsin K and 4.1 +/- 0.8 x 10^4 M^-1 s^-1 for cathepsin L.

Model. A conditional cohort of accessible cathepsin K, a closed
pulse that is zero by default like the cathepsin L cohort of
l09_serpinb13, meets the same free SERPINB13. Reuse that module's
Inhibition: an irreversible 1:1 trap plus nontrapping cleavage of
serpin into the shared cleaved pool. Only the measured K to L ratio
is used, 5.1/4.1 = 1.24, applied to the 1/(U T) trap scale chosen
there for cathepsin L. Absolute constants are not mapped to U and T.

What limits. Free SERPINB13 is the scarce partner once either
protease is present. It is now made by the RUNX1-repressed promoter
of l04_serpinb13_runx1, so more RUNX1 leaves more free cathepsin K,
the direction Boyapati et al. 2011 (PMID 21723253) measured. Each
cathepsin K trapped or cleaving takes serpin from the cathepsin L
trap, so more accessible cathepsin L survives to cut GTP-loaded
dynamin. Sum accessible_cytosolic_ctsk + serpinb13_ctsk for the
cohort, and add serpinb13_ctsk to serpin totals.

Assumed. The 0.7 nontrapping cuts per trap are the cathepsin L
figure of l09_serpinb13 (PMID 12809493), borrowed because no
stoichiometry of inhibition for cathepsin K is in the abstract.
Cathepsin K has no substrate, supply or loss here: its matrix and
lysosomal targets are unknown in this cell, not zero, and the free
amount is the readout. Exposure of either protease to cytosolic
serpin is hypothetical, as in l09_serpinb13. Implemented without a
run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_serpinb13 import Inhibition, inhibitor, spent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CathepsinKTrap(Inhibition):
    source = (
        "R-HSA-8938121; PMID 12504904: ka 5.1e4 against 4.1e4 M^-1 s^-1 "
        "for cathepsins K and L, measured. Ratio 1.24 on the 1/(U T) "
        "cathepsin L scale. The 0.7 excess cleavage is borrowed from L."
    )


ctsk = cell.stock(cytosol, "accessible_cytosolic_ctsk", U)
trapped = cell.stock(cytosol, "serpinb13_ctsk", U)
parts: tuple[Component, ...] = (
    # Free SERPINB13 keeps its one policy in l09_serpinb13.
    CathepsinKTrap(enzyme=ctsk, inhibitor=inhibitor, trapped=trapped, spent=spent,
                   binding=1.24 / (U * T)).named("l04_serpinb13_ctsk_trap"),
)
# A closed conditional pulse with no replacement, as for cathepsin L.
start: dict[Stock, Quantity] = {ctsk: 0 * U, trapped: 0 * U}
