"""The endosomal p14-MP1 scaffold completes the MEK1 activation loop.

R-HSA-5674130 (Reactome human release 99, MAP2K and MAPK activation) is a
BlackBoxEvent for MAP2K and MAPK phosphorylation at the endosome membrane,
with ARAF (P10398), LAMTOR2 (Q9Y2Q5, p14), LAMTOR3 (Q9UHA4, MP1) and MAP2K2
as input/output; its own references PMID 12479806, 21779496, 15118098 and
9733512 are taken from the packet as data.

  PMID 9733512 (Schaeffer et al., Science 1998 281:1668-1671): MP1 binds
  MEK1 and enhances activation of the cascade, with reported selectivity
  for MEK1 and ERK1 over MEK2 and ERK2. PMID 12479806 (Teis, Wunderlich,
  Huber, Dev Cell 2002 3:803-814): p14 holds MP1 on late endosomes and
  that localization is required for the signal, so the scaffold here is
  the membrane-associated complex, not a cytosolic one.

What is already present, and the distinct step. l10_araf puts both
activation-loop marks on MEK1 from a cytosol-accessible ARAF pool, by way
of single_activation_loop_phosphate_mek1, and l10_dusp7 runs active MEK1
onto ERK2 against DUSP7. The endosomal scaffold is absent, so this module
adds it: primed MEK1 binds the membrane Ragulator complex and the second
mark is written there, with ARAF retained as the catalyst.

No second pool of p14 and MP1. Both are subunits of the intact Ragulator
complex the cell already holds as arl5_accessible_ragulator (owned by
l11_arl5b, marked by l09_usp32_lamtor1), so the scaffold sites are drawn
from that pool and no LAMTOR2 or LAMTOR3 stock is declared here. The
consequence is a real coupling: when USP32 falls and LAMTOR1 ubiquitination
hides Ragulator from its clients (l09_usp32_lamtor1), endosomal MEK1
completion falls with it, and while a scaffold holds MEK1 it is not
available to ARL5B exchange or the RagC step.

What changes and what another component sees. single_activation_loop_
phosphate_mek1 falls while active_mek1 rises, so the cytosolic completion
in l10_araf and this endosomal route compete for the same primed cohort;
that stock gets the shared access policy in its owner's file with this
change. The downstream process that distinguishes the completed form is the
one l10_dusp7 already runs: only doubly marked MEK1 phosphorylates ERK2,
two ATP per ERK2 event, against DUSP7. l10_araf's own note, that single-mark
MEK1 activates no appreciable ERK, is what makes the second mark the
decisive step rather than a bookkeeping change. One ATP becomes ADP per
completed MEK1 here.

Default cell unchanged. Binding needs primed MEK1, which exists only once
active_araf is pulsed, and active_araf starts at 0, so at rest no Ragulator
is held and the mTORC1 and ARL5B routes see exactly what they see today.

Suggested comparison, not run here: pulse active_araf and compare active
MEK1 and doubly phosphorylated ERK2 with the Ragulator pool at its resting
1 U and after a USP32 withdrawal, and against l10_araf alone.

Counts. Each held unit is one Ragulator complex and one primed MEK1, both
counted in their own balances; completion returns the complex and sends one
MEK1 to active_mek1. ARAF is read, not consumed. Protons are buffered as in
l10_araf.

Values. Measured and not mapped: hepatocyte LAMTOR2 1.43e+05 and LAMTOR3
9.95e+05 copies/cell (PMID 35579278 EV2 Tab3 rows 10253 and 9871), a median
of three, which makes LAMTOR2 the limiting subunit of the pair by about
sevenfold but gives no ploidy, endosomal fraction or scale to U; the
Ragulator pool keeps its own 1 U reference and turnover in l11_arl5b, so
nothing is added for them. Borrowed: 1/(U T) association at unit MEK1 and
1/T dissociation from the KSR1-MEK1 pairing in l11_ksr1; 1/(U T) transfer
with 1 U saturation and first-order ATP from l10_araf. Assumed: a scaffold
holding MEK1 serves no other Ragulator client, which is the exclusivity a
one-complex-per-MEK1 state asserts and the main replaceable approximation
here, removable by reading the pool instead of spending it; the per-site
rate is the l10_araf rate, because the enhancement the source reports is
not given in transferable units, so what colocalization buys in this form
is only that scaffold-held MEK1 saturates independently of the free and
primed cytosolic cohorts, to be replaced by a measured fold-change; only
the primed cohort is scaffolded, which avoids a parallel implementation of
MEK1 priming, although PMID 9733512 binds MEK1 irrespective of its loop
state; the MEK2 and ERK1 arms of the event are left out, since the reported
selectivity is for MEK1 and ERK1 and this cell declares no ERK1, so the
ERK2 step this feeds in l10_dusp7 is the existing generic cascade and no
MP1-ERK1 claim is made.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_araf import active as araf, single as primed
from runs.contributions.l10_dusp7 import mek1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_arl5b import gef as ragulator
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeScaffold(Component):
    source = (
        "PMID 9733512 MP1 binding to MEK1 with PMID 12479806 p14-dependent "
        "late endosome localization. Borrow l11_ksr1 1/(U T) association at "
        "unit MEK1 and 1/T dissociation, and the l10_araf 1/(U T) transfer "
        "with 1 U saturation and first-order ATP. The scaffold is taken "
        "from the intact Ragulator pool and returned on completion, so the "
        "complex is held rather than consumed; ARAF is retained. The "
        "saturating term in the held cohort absorbs the unquantified "
        "enhancement the source reports."
    )
    scaffold: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * scaffold * primed,
                 per_cycle=[move(1, scaffold, held), spend(1, primed)])
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, scaffold), form(1, primed)])
    finish = cycle(rate=activity * kinase * atp * held / (1 * U + held),
                   per_cycle=[spend(1, held), form(1, scaffold), form(1, active),
                              move(1, atp, adp)], publish_extent=True)


held = cell.stock(cytosol, "late_endosome_mp1_p14_p_mek1", U)
parts: tuple[Component, ...] = (
    EndosomeScaffold(scaffold=ragulator, primed=primed, held=held, kinase=araf,
                     active=mek1, atp=atp_c, adp=adp_c).named("l11_mp1_mek1_completion"),
    # Release and completion both draw on the held complex. The Ragulator
    # pool keeps its single policy and turnover in l11_arl5b.
    Access(pool=held).named("mp1_p14_mek1_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
