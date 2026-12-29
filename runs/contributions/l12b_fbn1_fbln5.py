"""Which step makes fibrillin-1 negative for fibulin-5: it holds it away.

P35555 (FBN1) against Q9UBX5 (FBLN5), both secreted. PMID 19570982
(Choudhury et al. 2009, J Biol Chem 284:24553-24567; binding assays
with recombinant proteins and knockdown in cultured cells) reports
that fibulin-4 and fibulin-5 both bind the N-terminal region of
fibrillin-1, to different degrees, and that fibrillin-1 strongly
inhibited their binding to lysyl oxidase and to tropoelastin. It also
reports that fibulin-5 binds tropoelastin, binds lysyl oxidase only
weakly, and controls elastin deposition onto microfibrils.

So the negative sign is sequestration, not degradation or a change in
fibulin-5 itself. The physiological step is a competing contact: a
fibulin-5 held on a fibrillin-1 N-terminal site is not available to
tropoelastin or to lysyl oxidase. That is what is built here, and the
contact is deliberately a dead end. There is no onward bridge from
this complex to tropoelastin, which is the one thing that separates it
from the fibulin-2 route of l01_fbln2_fbn1: that module bridges a
fibrillin site to tropoelastin, because for fibulin-2 the evidence is
a bridge. For fibulin-5 the same record reports inhibition, so the
complex here only withholds.

Already present, and what is new. The same record is already cited by
l01_fbln5_efemp2 for the fibulin-5 contacts with tropoelastin, EFEMP2
and lysyl oxidase, and l06_fbln5 builds the tropoelastin-first route
and its deposition onto the LTBP4 scaffold. None of that is
reimplemented. What no module has is the fibrillin-1 contact itself,
which is the half of the record that carries the negative sign.

What changes for a downstream partner. The secreted fibulin-5 pool of
l02_ltbp4 is the one this draws on, so every fibulin-5 held on a
fibrillin site is one fewer for the tropoelastin pair of l06_fbln5,
and so fewer elastin patches deposited on the LTBP4 scaffold, and one
fewer for the EFEMP2 bridge and the lysyl-oxidase-tethered complex of
l01_fbln5_efemp2, which is where cross-linking of the l02_elastin
lysines happens. That is exactly the inhibition of tropoelastin and
lysyl oxidase binding the record measured, reached through the pools
the cell already has. Running the other way, the N-terminal sites are
the same ones MFAP2 (l05_mfap2), fibulin-2 (l01_fbln2_fbn1), ADAMTSL4,
ADAMTSL6 and ADAMTS10 occupy, so raising fibulin-5 crowds them off and
raising fibrillin-1 deposition draws fibulin-5 away from elastin. Both
partners return whole on release, so this is a redistribution.

Degrees, and what is not claimed. The record says the two fibulins bind
the N-terminal region to different degrees but gives no affinity, so
one encounter rate is used, the same the existing fibrillin contacts
use, and the difference between fibulin-4 and fibulin-5 is left
unmodeled rather than invented. Fibulin-4 has no pool here and none is
added. The site within the N-terminal region is not resolved, so one
site per fibulin-5 is assumed and the complex competes for the same
sites as the other partners without asserting a shared interface.
Secretion itself is not modeled: both proteins are already in the
cell's external, matrix-facing pools, which is the only context this
record supports.

Units and provenance. Measured: the N-terminal fibrillin-1 contact and
the strong inhibition of fibulin binding to lysyl oxidase and
tropoelastin; fibulin-5 control of elastin deposition onto microfibrils
(PMID 19570982). Borrowed: the 1/(U T) association and 0.5/T escape,
a 2 T dwell, of the l05_mfap2 fibrillin bridge, which the fibulin-2
route also uses, so all three contacts on these sites meet them on
equal terms; two uses per T for a shared pool from l09_turnover.
Assumed: one fibulin-5 per site, and that the complex has no onward
cargo, which is the record's inhibition read as an absence rather than
as a rate. No affinity, occupancy or matrix amount is converted to U.

Illustrative comparison, not a prediction. With the fibulin-5,
tropoelastin and LTBP4 pulse that l06_fbln5 describes, vary deposited
fibrillin-1 N-terminal sites from zero upward and compare held
fibulin-5, the tropoelastin pair, deposited elastin patches and the
lysyl-oxidase-tethered complex of l01_fbln5_efemp2. Then hold the
sites fixed and vary fibulin-5 to see it crowd MFAP2 and fibulin-2 off
the same sites. Implemented and parse-checked only; not exercised in
any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ltbp4 import fibulin
from runs.contributions.l05_fbn1 import amino
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AminoSequestration(Component):
    source = (
        "PMID 19570982 gives the N-terminal fibrillin-1 contact and the "
        "strong inhibition of fibulin binding to lysyl oxidase and "
        "tropoelastin, with no affinity, site or rate. Assume one "
        "fibulin-5 per site and borrow the l05_mfap2 fibrillin bridge "
        "scales, 1/(U T) association and 0.5/T escape. The complex has "
        "no onward contact on purpose: the record reports that "
        "fibrillin-1 withholds the fibulin from tropoelastin and lysyl "
        "oxidase, so withholding is the whole mechanism, unlike the "
        "fibulin-2 bridge of l01_fbln2_fbn1. The site is returned on "
        "release and the fibulin rejoins its secreted pool, so neither "
        "partner is consumed and neither gets a loss term here."
    )
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * site * free,
                 per_cycle=[move(1, site, held), spend(1, free)], publish_extent=True)
    escape = cycle(rate=off * held, per_cycle=[move(1, held, site), form(1, free)])


held = cell.stock(cytosol, "matrix_fbn1_amino_fbln5", U)
parts: tuple[Component, ...] = (
    # Secreted fibulin-5 keeps the single policy l06_fbln5 holds over it, and
    # the fibrillin N-terminal sites keep the one this change adds to their
    # owner l05_fbn1; neither gets a second policy here. The complex declared
    # here has one claim, its own release, so it needs none. No supply or
    # loss is added for either partner: l02_ltbp4 and l05_fbn1 own those.
    AminoSequestration(site=amino, free=fibulin, held=held).named("l12b_fbn1_fbln5_sequestration"),
)
# Count one fibulin-5 across the secreted pool, the tropoelastin pair and
# patches of l06_fbln5, the EFEMP2 and lysyl oxidase complexes of
# l01_fbln5_efemp2, and this held state; one N-terminal site across vacant,
# MFAP2-, fibulin-2-, ADAMTS-occupied and this held state.
start: dict[Stock, Quantity] = {held: 0 * U}
