"""The mark that keeps NuMA off the cortex until CDK1 activity falls.

R-HSA-380278, "CCNB1:p-T160-CDK1 phosphorylates NUMA1", in Mitotic
Prophase, with CCNB1 as the catalyst group and NUMA1 as input and output.
l12_numa1 owns the mitotic NuMA dimers and what they do: they bind the
cortical GPSM2-Gai sets, recruit dynein and dynactin, and so pull on
astral microtubules. Every dimer in that pool is competent to do it, at
every stage, because nothing marks them. This adds the mark.

The question in two parts. Enzyme and form: cyclin B1 with CDK1, and the
substrate form is the free mitotic dimer, not the cortical complex; the
product is the same dimer carrying a phosphate, and that is the whole
difference. Downstream, what distinguishes the phosphorylated form is that
it is excluded from the cortex: l12_numa1's cortical motor reads the
unphosphorylated pool, so a marked dimer cannot take a GPSM2-Gai set, and
the cortical dynein-dynactin that positions the spindle falls with it.
The mark is therefore a timer rather than a switch on NuMA itself. While
cyclin B-CDK1 activity is high the dimers stay marked and off the cortex;
as the activity falls the phosphatase wins and the same dimers become
competent, which is how one kinase pool sets when cortical pulling begins.

That makes this the third thing this slot has hung on the same kinase pool,
and they are not independent: the CDK1 that marks NuMA here is the CDK1
that ejects PHF8 from chromatin in l06b_phf8_cdk1, licenses PLK1 onto
condensin II in l06b_ncapd3_cdk1 and releases CDH1 from the APC/C in
l06b_fzr1_dissociation. All four draw on one cohort and one ATP pool, so
raising it does all four at once, which is the point of a master kinase and
is now something the cell can show.

Evidence
- The event's references, PMID 7769006 and PMID 23921553, on
  phosphorylation of NuMA by the cyclin B-CDK1 kinase and on the
  consequences of that mark for NuMA's mitotic localisation. The content
  used is the reaction the event names: the dimer is phosphorylated by
  this kinase, and the marked form behaves differently from the unmarked
  one. No rate is taken from either.
- l12_numa1 owns the dimer pool and the cortical route it feeds.
  l06_ireb2 owns the available cyclin B1-CDK1 pair and its ceiling.
  l10_cdca5_cdk1, l06b_phf8_cdk1 and l06b_ncapd3_cdk1 established how this
  cell writes a CDK1 mark: one ATP per phosphate, the kinase read and
  retained, and a lumped first-order removal for a phosphatase nobody has
  identified in the model.
- Packet datum, Mathieson et al., PMID 29449567, Data 2 row 3145: NUMA1
  half-life 21.5 and 23.1 h in non-dividing primary human hepatocytes.
  Read as context only. There is no hours-to-T mapping here, NuMA's
  retirement is not owned by anything in this cell, and nothing in this
  module supplies or retires it, so no loss is added or duplicated.

Measured, borrowed, assumed
- Measured: that cyclin B-CDK1 phosphorylates NuMA in mitosis, and that
  the phosphorylated protein is handled differently at the cortex.
- Borrowed: the 1/(U² T) CDK transfer scale and one-ATP-per-mark form from
  l05_cdc25a and l10_cdca5_cdk1; the 1/T lumped removal from
  l10_cdca5_cdk1; the Cdk1Marking component of l06b_phf8_cdk1, reused
  unchanged so that every CDK1 mark in this slot's work has one definition.
- Assumed: one representative phosphate, where NuMA carries several CDK
  consensus sites and T2055 is the one usually named; a 0.1/T return,
  slower than the 1/T used for sororin, standing for a phosphatase that
  only becomes effective as the kinase falls, which is what makes the mark
  a timer. That rate is the first value to replace, and the comparison
  below is built to show how much the timing rests on it.
- Assumed compartment: the available cyclin B1-CDK1 pair of l06_ireb2 is
  read here rather than the nuclear pool l04_rnmt_t77 shuttles it into,
  because NuMA sits in this cell's cytosol and because in prophase the
  envelope breaks down. That is the same choice l06b_fzr1_dissociation
  made for the APC/C and the opposite of the one the chromatin substrates
  needed.
- Not inferred: any effect of the mark on NuMA's other partners. The
  dimer appears in l12_numa1_spag5, l12_epb41l2_numa, l01_numa_end,
  l02b_numa_bundle and l01_map4_sliding, and whether the phosphate changes
  any of those contacts is an unknown here, not a zero; only the cortical
  route is affected, and only because it reads the pool this mark drains.

Material
One dimer and one phosphate: marking moves a dimer out of the competent
pool and spends one ATP for one ADP, and the removal brings it back and
returns one phosphate to the shared cytosolic pool. Nothing creates or
retires NuMA here and the kinase is retained.

Change made in another owner's file: l12_numa1 now shares its dimer pool,
which its cortical recruitment and this mark both spend, and a pool two
components spend needs one ceiling, declared with the stock. No import of
this module is added there.

Comparison, once execution returns: with the cortical sets supplied, raise
the cyclin B1-CDK1 pair and follow free and phosphorylated dimers,
cortical NuMA, cortical dynein-dynactin and the ATP debit; then lower the
kinase and watch the cortex fill as the phosphatase catches up. Vary the
removal rate to see how much of the timing is that assumption. Count each
dimer once across free, marked and all its cortical states.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ireb2 import pair as cdk1
from runs.contributions.l06b_phf8_cdk1 import Cdk1Marking
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_numa1 import numa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NumaMarking(Cdk1Marking):
    source = (
        "Reactome R-HSA-380278 with PMID 7769006 and PMID 23921553 on the "
        "cyclin B-CDK1 phosphorylation of NuMA. Reuse the Cdk1Marking "
        "component and its borrowed 1/(U² T) scale unchanged. One "
        "representative phosphate for several CDK consensus sites, with "
        "T2055 the one usually named. The available cyclin B1-CDK1 pair is "
        "read and retained; the envelope has broken down in prophase, so "
        "the cytosolic pool is the right one for a cytosolic substrate."
    )


class MarkRemoval(Component):
    source = (
        "No phosphatase for this site is in the model. Assume an effective "
        "0.1/T return, slower than the 1/T l10_cdca5_cdk1 uses for "
        "sororin, so that the mark persists while kinase activity is high "
        "and clears as it falls. That ordering is what makes the mark a "
        "timer for cortical pulling; the rate itself is a placeholder. One "
        "phosphate to the shared cytosolic pool."
    )
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    restore = cycle(
        rate=turnover * marked,
        per_cycle=[move(1, marked, free), form(1, pi)],
        publish_extent=True,
    )


# One new state of a dimer that already exists. The dimer pool, its
# ceiling, the kinase and the nucleotides belong to their own owners.
marked = cell.stock(cytosol, "phospho_mitotic_numa1_dimers", U)
parts: tuple[Component, ...] = (
    NumaMarking(kinase=cdk1, substrate=numa, marked=marked, atp=atp_c,
                adp=adp_c).named("l06b_numa_cdk1_marking"),
    MarkRemoval(marked=marked, free=numa, pi=phosphate_c).named("l06b_numa_mark_removal"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
