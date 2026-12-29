"""R-HSA-381537. PAPP-A2 is the protease for the IGFBP5 complex.

l01_igfbp5 assembles the other serum ternary complex, one IGF1 on one
IGFBP5 with the acid-labile subunit it declares and that l01_igfals
competes for, and stops there: nothing cut it. This record is the cut,
and its enzyme is the one that matters. Overgaard et al. 2001
(PMID 11788658), the reference the record carries for it, identified
pappalysin-2 as the protease that cleaves IGFBP-5, distinguishing it
from PAPP-A, whose substrate is IGFBP-4 and whose cleavage of the loaded
IGFBP4 carrier l02_igfbp4 already builds with its own PAPP-A sites. So
the two pappalysins are not interchangeable here: this file gives
PAPP-A2 its own cohort rather than reading those sites.

What limits it. The complex, and the enzyme. The complex exists only
while IGFBP5 has loaded an IGF1 and taken the acid-labile subunit, and
that subunit is the partner l01_igfals draws for its own IGFBP3 ternary
complex, so the two carriers compete for it upstream of either protease.
On the enzyme side the cohort is conditional and starts empty, the
convention these files use for a secreted activity whose local amount is
not set, so nothing is cut until it is supplied.

How it affects the next use of the product. One IGF1 returns to the
released pool of l11_syt10, the same pool that IGFBP3 and IGFBP4 load
from and that a receptor reads, so cleaving the IGFBP5 complex puts
hormone back into the shared competition exactly as the cathepsin G and
metalloproteinase cuts of the IGFBP3 complex do in
l08b_ctsg_igf_release and l08b_mmp_igf_release. The three routes now
free hormone from two different carriers, which is what makes the
carriers a reservoir rather than a sink. The cut remainder keeps the
cleaved IGFBP5 and its acid-labile subunit together, and the subunit is
not returned to the free pool: whether it survives intact is not
resolved, and returning it would quietly recycle the partner the two
carriers compete for. That is an unknown held as a ledger.

Evidence by kind. Measured: PMID 11788658 for pappalysin-2 cleaving
IGFBP-5, with the record's other references (PMID 12379487,
PMID 17047378, PMID 12466191) covering the family. Only the identity of
the enzyme and its substrate is taken from them. Borrowed: the whole
form. The TernaryCleavage component of l08b_ctsg_igf_release is
instantiated unchanged, so this cut keeps its one turnover per T per unit
enzyme, its 1 U substrate midpoint and its single irreversible step with
no enzyme-substrate intermediate, which l02_igfbp4 does keep for PAPP-A
on the loaded IGFBP4 carrier; the supply and loss of the cohort borrow
the 20 T secreted-activity scale used for the PAPP-A sites there.
Assumed: equal activity on this complex to the other two cuts, since
nothing here distinguishes their rates, and one IGF1 and one remainder
per cut. Unknown, not zero: no kcat, Km or cleavage site is converted,
and whether PAPP-A2 also acts on the IGFBP3 complex is left out, since
the reference separates the two pappalysins by substrate.

Compare released IGF1, both ternary complexes, free acid-labile subunit
and the IGFBP4 route at matched IGF1 as PAPP-A2 varies, including zero,
and against the two IGFBP3 proteases to see the carriers emptied from
both ends. Count IGF1 across free, binary, ternary and remainder for
each carrier. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_igfbp5 import ternary
from runs.contributions.l08b_ctsg_igf_release import TernaryCleavage
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PappalysinTwoCleavage(TernaryCleavage):
    source = (
        "R-HSA-381537 with PMID 11788658 for pappalysin-2 cleaving "
        "IGFBP-5, which is why this is a separate cohort from the "
        "PAPP-A sites of l02_igfbp4. Every constant is the "
        "l08b_ctsg_igf_release one, so the three cuts in the cell differ "
        "only in enzyme and substrate; no kcat or Km is converted, and "
        "the single irreversible step omits the enzyme-substrate "
        "intermediate that l02_igfbp4 keeps for PAPP-A."
    )


# Declared here with their starting amounts: the conditional PAPP-A2
# cohort and the cut remainder, which nothing draws.
sites = cell.stock(cytosol, "outside_active_pappa2_sites", U)
remainder = cell.stock(cytosol, "outside_cleaved_igfbp5_als", U)
parts: tuple[Component, ...] = (
    PappalysinTwoCleavage(enzyme=sites, complex_=ternary, hormone=released,
                          remainder=remainder).named("l08b_pappa2_igfbp5_cleavage"),
    # Formation in l01_igfbp5 and this cut both move the complex, and the
    # cut is its only draw, so no policy is needed on it; the enzyme
    # cohort is read by this one component and drawn only by its loss.
    Access(pool=sites).named("l08b_pappa2_sites_access"),
    synthesis(sites, 0 * U / T, source="Optional local active PAPP-A2 delivery, as for PAPP-A."),
    degradation(sites, 0.05 / T, source="Borrow the 20 T secreted-activity scale of l02_igfbp4."),
)
start: dict[Stock, Quantity] = {sites: 0 * U, remainder: 0 * U}
