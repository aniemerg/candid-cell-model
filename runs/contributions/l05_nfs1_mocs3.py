"""R-HSA-947514. Where the sulfur comes from: l05_mocs3 asked for it
to be supplied explicitly, and this is the enzyme that supplies it.

l05_mocs3 allocates one MOCS3 pool between URM1 and MOCS2A, spending
a stock it calls donatable sulfur and saying in its own words to
"supply sulfur explicitly", so that pool has no producer and the
whole thiolation arm, URM1 conjugation in l04_urm1 and the charged
MOCS2A of molybdenum cofactor synthesis, runs on a seeded amount.
This file is the step that fills it.

NFS1 (Q9Y697) is a pyridoxal-phosphate cysteine desulfurase: it takes
the sulfur of L-cysteine onto its own active-site cysteine as a
persulfide, leaving L-alanine, and hands that sulfane sulfur to an
acceptor. The event names the PLP-bound, Lys198 form of the enzyme
and MOCS3 as the acceptor, with PMID 18650437 behind it. The
hepatocyte abundance of 1.33e5 copies per cell (PMID 35579278, EV2
Tab3 row 10462) and the half-lives of 51.3 and 50.7 hours (PMID
29449567, Data 2 row 3009) are of record and are not mapped to U or T;
the standing amount and lifetime here are the cell's usual assumed
scales. The cysteine half-saturation is not assumed: l03_nfs1, which
models the separate matrix relay, records from this same reference a
measured 434.75 micromolar L-cysteine Km for recombinant NFS1 in a
sulfur-transfer study of cytosolic MOCS3, and says not to apply it to
the assembled matrix machinery. That is exactly the reaction here, so
the value is used, as 0.435 U at the 1 mM per U convention this cell
uses for cytosolic small molecules. A different cysteine scale would
move it.

What limits the step: free cytosolic cysteine, which protein
synthesis, glutathione synthesis through l06_cth and the taurine and
persulfide routes all draw on, and the enzyme itself. So the
thiolation of tRNA wobble uridines and the molybdenum cofactor both
now compete with glutathione for cysteine sulfur, which is the
connection worth having: raise the cysteine supply and both arms
move together.

What the product does next: each transfer adds one unit to the
donatable sulfur pool that MOCS3 adenylates and passes to URM1 or
MOCS2A under the allocation that file declares, and one alanine to
the cytosolic pool. So the sulfur arrives where it was being assumed,
and the amount available is now set by cysteine rather than by a
starting value.

Absorbed or unresolved: the persulfide intermediate on the enzyme is
not resolved, so sulfur moves from cysteine to the acceptor pool in
one step and the enzyme is not caught carrying it; the PLP cofactor,
the LYRM4 and acyl-carrier partners of the mitochondrial complex, and
the separate mitochondrial pool that feeds iron-sulfur cluster
assembly are not modeled, and this cytosolic activity is kept apart
from the matrix persulfide chemistry of l03_cars2_persulfide and
l01_sqor rather than pooled with it. Which compartment supplies the
cytosolic acceptor is itself debated and is absorbed here into a
cytosolic enzyme. No rate or Km is reported in a usable form, so the
turnover is the cell's unit-input scale with a 1 U half-saturation on
cysteine, as l05_mocs3 uses for its carriers. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_mocs3 import sulfur
from runs.contributions.l06_cth import cysteine
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CysteineDesulfuration(Component):
    source = (
        "Reactome R-HSA-947514 with Q9Y697 and PMID 18650437. One "
        "cysteine gives one alanine and one sulfane sulfur to the "
        "acceptor pool, with the enzyme retained and its persulfide "
        "intermediate absorbed. Measured: 434.75 micromolar L-cysteine "
        "Km for recombinant NFS1 in the cytosolic MOCS3 transfer, as "
        "recorded in l03_nfs1 from the same reference, taken as 0.435 U "
        "at 1 mM per U. Assumed: 1/T turnover per enzyme, since no "
        "kcat is reported. PLP and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    sulfane: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.43475 * U, within=(0.001, 1000))
    desulfurate = cycle(
        rate=turnover * enzyme * substrate / (half + substrate),
        per_cycle=[move(1, substrate, residue), form(1, sulfane)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_plp_nfs1", U)
parts: tuple[Component, ...] = (
    CysteineDesulfuration(enzyme=enzyme, substrate=cysteine, residue=alanine,
                          sulfane=sulfur).named("l05_nfs1_cysteine_desulfuration"),
    # Cysteine keeps its owner's allocation in l06_cth and the sulfur
    # pool the share declared in l05_mocs3; alanine is only formed here.
    # Only the enzyme is declared.
    synthesis(enzyme, 0.05 * U / T, source=(
        "Assume balanced delivery at 1 U active enzyme. The measured "
        "hepatocyte count is not mapped to U. No Translation makes it."
    )),
    degradation(enzyme, 0.05 / T, source=(
        "Assume a 20 T lifetime. The measured 51 hour half-life is not "
        "mapped to T."
    )),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
