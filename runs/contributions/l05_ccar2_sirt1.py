"""R-HSA-3371537. DBC1 holds SIRT1, and SIRT1 is read by most of the
nuclear deacetylation in this cell without ever being spent.

Zhao et al., Nature 451:587 (2008), PMID 18235502, and Kim et al.,
Nature 451:583 (2008), PMID 18235501, both human cells: DBC1 binds
SIRT1 directly and inhibits its deacetylase activity, and depleting
DBC1 raises SIRT1 activity on its substrates. Raynes and
Westerheide, PLoS One 8:e54364 (2013), PMID 23349863, HeLa and
HEK293: SIRT1 activates HSF1 by deacetylating it, heat shock raises
the NAD+/NADH ratio and SIRT1 at the hsp70 promoter, and AROS and
DBC1 change hsp70 transcription, HSF1 acetylation state and HSF1
recruitment to that promoter. The gene symbol DBC1 is ambiguous in
sequence databases, where it can mean BRINP1; the SIRT1 modulator of
these papers is CCAR2, and that is the name used here.

Limiting free partner: nuclear SIRT1. One CCAR2 binds one SIRT1
reversibly and the complex is inactive, so the enzyme is withdrawn
rather than merely slowed. Until now every user read SIRT1 in a rate
and none spent it, so an unlimited amount of deacetylation was
available from one unit of enzyme. Competing and downstream
reactions that see the change: HSF1 K80 deacetylation at the HSPA1A
locus (l04_hsf1_k80), which in turn sets how long the trimer stays
on the promoter and so the HSPA1A message of l03_hsbp1 and the
return of the chaperone assembly to l02_dnajb1; H4K16 reopening
(l07_sirt1); and the CLOCK:BMAL1, PER, CRY, MITF and FOXO3
acetylation routes that read the same nuclear pool. The HSPA1A
output is the chain the 2013 paper measured, so the comparison this
file makes is the one that study reports: vary CCAR2 at matched
SIRT1, NAD+ and marked HSF1 and compare HSPA1A message with
HSF1 K80 acetylation. SIRT1 is conserved over free plus held, and
CCAR2 over free plus held apart from supply and loss.

Default cell unchanged: CCAR2 starts at zero with its supply off, so
nothing is sequestered until a context supplies it. Setting a
standing CCAR2 amount would lower every SIRT1 result in the cell at
once, which is the comparison to run deliberately rather than a new
baseline to impose. Cells do hold much of their SIRT1 in this
complex, so the zero default understates the resting restraint.

Absorbed or unresolved: inhibition is complete while bound, a
limiting case of the partial inhibition the two 2008 papers report.
The release of SIRT1 from CCAR2 under stress, the ATM and ATR
phosphorylation of CCAR2 that strengthens binding, and the
competition between CCAR2 and AROS, the positive modulator of the
same 2013 paper, are left out, not set to zero. No affinity or rate
is taken from any of the three studies; the encounter and residence
are the cell's standard unit scales. CCAR2 and SIRT1 are both absent
from the hepatocyte abundance and half-life tables read here, so the
supply, the lifetime and the standing amount are assumed.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_sirt1 import sirt1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DeacetylaseRestraint(Component):
    source = (
        "PMID 18235502 and PMID 18235501 for direct binding and "
        "inhibition of SIRT1 by CCAR2. No affinity is reported in a "
        "form that maps to U. Assume one CCAR2 per SIRT1 with the "
        "cell's standard 1/(U T) encounter and 2 T residence, and "
        "that the held enzyme is fully inactive. The enzyme is "
        "returned intact on release."
    )
    restraint: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * restraint * enzyme,
                 per_cycle=[spend(1, restraint), spend(1, enzyme), form(1, held)],
                 publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[spend(1, held), form(1, restraint), form(1, enzyme)])


restraint = cell.stock(nucleus, "free_ccar2", U)
held = cell.stock(nucleus, "ccar2_sirt1", U)
parts: tuple[Component, ...] = (
    DeacetylaseRestraint(restraint=restraint, enzyme=sirt1, held=held).named("l05_ccar2_sirt1_restraint"),
    # Binding and loss draw on free CCAR2; release is the only draw on
    # the complex. Nuclear SIRT1 is drawn here and by the resolved
    # HSF1 engagement of l05_sirt1_hsf1, which declares its one policy.
    Access(pool=restraint).named("l05_free_ccar2_access"),
    synthesis(restraint, 0 * U / T, source=(
        "Optional CCAR2 supply, off by default so the resting cell "
        "keeps its unrestrained SIRT1. No Translation makes it."
    )),
    degradation(restraint, 0.1 / T, source=(
        "Assume a 10 T lifetime for the free protein, the cell's usual "
        "scale for a nuclear factor. The complex is protected."
    )),
)
start: dict[Stock, Quantity] = {restraint: 0 * U, held: 0 * U}
