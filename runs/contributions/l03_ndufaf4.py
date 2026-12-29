"""UP-Q9P032. NDUFAF4 pairs with NDUFAF3 to make the early complex I set.

UniProt Q9P032 (2026_04, read): NDUFAF4 is a mitochondrial membrane
protein with a lipid anchor, involved in assembly of complex I
(PMID 18179882, patient muscle and fibroblasts: both the protein and
assembled complex I fall, and wild-type cDNA restores complex I
activity; abstract read). PMID 19463981 (Saada 2009, abstract read)
reports that NDUFAF3 interacts tightly with NDUFAF4 and that both are
complex I assembly proteins.

l03_ndufs3 holds the two as one lumped "NDUFAF3/4 set" that captures
free NDUFS2 and NDUFS3 and releases the pair before N2 addition, with
one effective supply and loss for the set. Neither protein had an
amount of its own, so neither could limit the other.

Here free NDUFAF3 and free NDUFAF4 pair reversibly into that same set.
Another component sees the Q-module start to depend on both: with
either protein short, fewer sets form, fewer NDUFS2:NDUFS3 pairs are
held and passed to the NDUFS8 and NDUFS7 steps of l03_ndufs8, and
fewer modules reach the ND1 junction of l03_ndufa9 and complex I. The
free proteins are also lost while unpaired, so a shortage of one wastes
the other.

The effective supply of whole sets in l03_ndufs3 is kept as background,
as for the other explicit cohorts in this cell, so the default cell is
unchanged, and both free cohorts start empty. The lipid anchor, the
membrane localization and the reported effect of NDUFAF4 on cell
invasiveness are named and not implemented. Proteins are conserved
across free and paired forms, apart from their own loss. Implemented,
not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_ndufs3 import factors
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FactorPairing(Component):
    source = (
        "PMID 19463981 for the tight interaction and PMID 18179882 for "
        "the assembly requirement; no rate in either abstract. Assumed: "
        "one of each per set, pairing at 1/(U T) and a mean 10 T before "
        "an idle set parts, the capture and residence scale of the other "
        "complex I assembly factors here, so most of a unit of each is "
        "paired at unit amounts. A set holding subunits does not part, "
        "which l03_ndufs3 already represents by its held state."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.1 / T, nonnegative=True)
    pair_up = cycle(rate=binding * first * second,
                    per_cycle=[spend(1, first), spend(1, second), form(1, paired)],
                    publish_extent=True)
    separate = cycle(rate=parting * paired,
                     per_cycle=[spend(1, paired), form(1, first), form(1, second)])


ndufaf3 = cell.stock(matrix, "free_ndufaf3", U)
ndufaf4 = cell.stock(matrix, "free_ndufaf4", U)
# Mathieson PMID 29449567 Data 2 row 2952: NDUFAF4 half-lives 73.002 and
# 69.776 h in non-dividing hepatocytes, gene level, total protein. Mean
# on the 10 min per T clock this family uses, applied to the free form
# as a proxy. NDUFAF3 has no row here, so it borrows the same rate.
loss = 0.693147 / (71.389 * 6 * T)
parts: tuple[Component, ...] = (
    FactorPairing(first=ndufaf3, second=ndufaf4, paired=factors).named("l03b_ndufaf3_4_pairing"),
    Access(pool=ndufaf3).named("l03b_free_ndufaf3_access"),
    Access(pool=ndufaf4).named("l03b_free_ndufaf4_access"),
    *(part for protein, label in ((ndufaf3, "NDUFAF3"), (ndufaf4, "NDUFAF4")) for part in (
        synthesis(protein, 0 * U / T, source=f"Optional free {label} cohort. The whole-set supply stays in l03_ndufs3."),
        degradation(protein, loss, source="Hepatocyte NDUFAF4 half-life proxy above, borrowed for both."),
    )),
)
# The paired set keeps its policy, supply and loss with its owner in
# l03_ndufs3. Illustrative: supply one free cohort and vary the other,
# then compare held NDUFS2:NDUFS3 pairs and completed Q modules.
start: dict[Stock, Quantity] = {ndufaf3: 0 * U, ndufaf4: 0 * U}
