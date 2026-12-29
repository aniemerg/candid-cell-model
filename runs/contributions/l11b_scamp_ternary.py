"""SCAMP3 joins the SCAMP1-SCAMP2 pair and leaves the EGFR return short of sites.

CORUM-3262 asks the same two questions as CORUM-1695 for the ternary
SCAMP1-SCAMP2-SCAMP3 complex (SCAMP1 O15126, SCAMP2 O15127, SCAMP3
O14828, PMID 9224770, GO:0006892 post-Golgi vesicle-mediated transport).

Not a second copy of the binary assembly. l11b_scamp1_scamp2 owns the
SCAMP1-SCAMP2 pair from CORUM-1695 and its competition with the NHE5
adaptor pool. This file builds the ternary complex on top of that pair
rather than from free subunits again, so each subunit still has one
owner and the two CORUM entries describe one nested assembly instead of
two parallel ones: free SCAMP1 and free SCAMP2 pair, and SCAMP3 adds to
the pair. Dissociation of the ternary complex returns the pair, not the
free subunits.

The step and the competition. The SCAMP3 cohort in this cell is
l09_scamp3's endosomal, multi-monoubiquitylated pool, which selects
ubiquitinated EGFR for return to the surface (O14828, PMID 19158374) and
is returned as a free sorting site after each transit, feeding the
sorted cargo of l12_spry2 from the early endosome pool of l12_trak1.
While SCAMP3 sits in the ternary complex it is not a sorting site, so
the downstream reaction that changes is EGFR recycling: fewer receptors
selected per unit of early cargo, with the receptor itself untouched.
The same event also holds SCAMP2 one step further from the NHE5 adaptor
pool, so the two post-Golgi routes this cell already models, receptor
return and NHE5 surface delivery, now compete through one assembly.

Approximation to flag. CORUM-3262 does not state a modification state
for its SCAMP3 subunit, and the only SCAMP3 stock in this cell is the
ubiquitinated endosomal form, so that is the cohort used here. If an
unmodified SCAMP3 pool is added later, this component should read it
instead; nothing else would change. Stoichiometry is assumed one of
each, supported but not proven by the near-equimolar hepatocyte
abundances of the three subunits, 2.43e+05, 2.48e+05 and 1.92e+05
copies/cell (Niu et al. 2022, PMID 35579278, EV2 Tab3 rows 2195, 2196
and 2131, estimated median of 3; whole-cell, so none is mapped onto U
and the modified recycling fraction stays unknown, as l09_scamp3 also
notes).

Rates. Borrowed, since PMID 9224770 reports no affinity: the same
one-to-one SkaPairing capture and escape scales l11b_scamp1_scamp2 uses
for the binary step, so the two layers of the assembly are on one scale.
No turnover is added here; the pair keeps its loss through free SCAMP1
in l11b_scamp1_scamp2 and SCAMP3 keeps its own in l09_scamp3, which is
an approximation in that complexed subunits are briefly exempt from
both. Both partners are retained in the complex and released on escape.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_scamp3 import active as scamp3
from runs.contributions.l11b_scamp1_scamp2 import complexed as pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TernaryAddition(SkaPairing):
    source = (
        "CORUM-3262 with PMID 9224770: SCAMP1, SCAMP2 and SCAMP3 in one "
        "complex, annotated to post-Golgi vesicle-mediated transport. "
        "Measured: the association. Assumed: that the ternary complex "
        "forms by SCAMP3 adding to the CORUM-1695 pair rather than by an "
        "independent route, which keeps one owner per subunit; and one "
        "SCAMP3 per pair, supported by the near-equimolar abundances in "
        "PMID 35579278 EV2 Tab3 rows 2195, 2196 and 2131. Borrowed: the "
        "one-to-one capture and escape scales of this cell's SkaPairing, "
        "as in l11b_scamp1_scamp2; no affinity is reported. The SCAMP3 "
        "read here is l09_scamp3's endosomal ubiquitinated cohort, the "
        "only one in the cell, and it is the same pool its EGFR sorting "
        "spends, which is the point of the change."
    )


ternary = cell.stock(cytosol, "scamp1_scamp2_scamp3", U)
parts: tuple[Component, ...] = (
    TernaryAddition(first=pair, second=scamp3, pair=ternary).named(
        "l11b_scamp_ternary_assembly"),
)
start: dict[Stock, Quantity] = {ternary: 0 * U}
