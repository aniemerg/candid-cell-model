"""The CDK1 mark on CAP-D3 is what lets PLK1 onto condensin II.

R-HSA-2294600, "CDK1 phosphorylates condensin II subunit NCAPD3", in
Condensation of Prophase Chromosomes, with CCNB1 P14635 as the catalyst
group. l07_condensin_ii docks a preassembled SMC2/SMC4/NCAPH2/NCAPD3/
NCAPG2 complex on H4K20me1 and says where it stops: "No motor activity or
global compaction is inferred from recognition." The docked complex
therefore sits on the mark and cycles off again at a fixed rate, with
nothing distinguishing a prophase complex from an interphase one. This
adds the mark that does, and the kinase it admits.

The question in two parts. Enzyme and form: the catalyst is CDK1 in
complex with cyclin B1, the same nuclear pool l04_rnmt_t77 owns and that
l10_cdca5_cdk1 and l06b_phf8_cdk1 also use, and the substrate is the
NCAPD3 subunit of the already-docked condensin II, not the free complex,
because the measured mark and its consequence are on chromosomes.
Downstream, what distinguishes the marked form is that PLK1 will act on
it and will not act on the unmarked one: the CDK1 mark is the licence, and
the second kinase follows only where the first has been. The marked states
also stay on H4K20me1 instead of cycling off at the unphosphorylated rate,
so each one holds a tail that KMT5B and L3MBTL1 cannot have.

This closes a loop with the other prophase reaction in the same pathway.
l06b_phf8_cdk1 has the same kinase eject the H4K20me1 demethylase, which
spares the mark; here the same kinase makes the complex that reads that
mark hold on to it. Both effects need the same CCNB1:CDK1 pool, so they
rise together and compete for the same ATP.

Evidence
- Abe, Nagasaka, Hirayama, Kozuka-Hata, Oyama, Aoyagi, Obuse and Hirota,
  Genes Dev 25, 863 (2011), the event's reference PMID 21498573, "The
  initial phase of chromosome condensation requires Cdk1-mediated
  phosphorylation of the CAP-D3 subunit of condensin II". Measured in
  human cells: CDK1 phosphorylates CAP-D3, that phosphorylation is
  required for PLK1 recruitment to condensin II and for the initial phase
  of condensation, and PLK1 then phosphorylates further subunits.
- l07_condensin_ii, from R-HSA-2301205 and PMID 20622854, owns the complex,
  its H4K20me1 contact, its mitotic gate and its starting cohort. None of
  that is duplicated: this module only adds states downstream of its
  docked one.
- l10_cdca5_cdk1 established the pattern this follows, for the same kinase
  pool: a CDK1 mark, then a PLK1 step that acts only on the marked form,
  one phosphate counted per kinase step, both kinases retained, and a
  lumped phosphatase returning the phosphates. The PLK1 cohort is
  l01_gravin's, optional and starting empty, read and never consumed.
- Packet datum, Niu et al., PMID 35579278, EV2 Tab3: SMC4 4.63e3 copies
  per cell in primary human hepatocytes, row 9440. Read as context only:
  it is a total for one subunit in a non-dividing tissue, not a
  chromosome-bound prophase fraction, and there is no mapping to U. It
  does say condensin II is a low-abundance complex, which is consistent
  with the 0.5 U cohort its owner starts with. No starting amount is taken
  from it and none is changed here.

Measured, borrowed, assumed
- Measured: that CDK1 phosphorylates CAP-D3, that the mark is required for
  PLK1 to reach condensin II, and that both are required for the initial
  phase of condensation.
- Borrowed: the 1/(U² T) transfer scale and the one-ATP-per-mark form used
  by l10_cdca5_cdk1 and l01_sgo1 for exactly this kinase pair; the 1/T
  lumped dephosphorylation scale from the same place; the nuclear
  CCNB1:CDK1 pool and the PLK1 cohort.
- Assumed: that PLK1 acts only on the CDK1-marked complex, with no
  unmarked route, which is what the requirement in the cited work says and
  is the same choice l10_cdca5_cdk1 made for its PLK1 step; one
  representative phosphate for the CDK1 mark and one for the PLK1 step,
  since neither paper's site assignments are transferred here, where
  CAP-D3 T1415 is the named CDK1 site and PLK1 acts on several subunits.
- Assumed, and the weakest value: a 0.1/T release of the marked complex
  from H4K20me1, fivefold slower than the 0.5/T its owner gives the
  unmarked complex. The direction is what "initial phase of condensation"
  means, a complex that stays on chromatin, but no residence time is
  measured and the fivefold is a placeholder. It is the first value to
  replace, and the comparison below is designed to show how much rests
  on it.
- Not inferred: loop extrusion, compaction or any motor step. This stops
  where its owner stops, at a licensed complex holding a mark, and says
  nothing about what the complex then does to DNA.

Material
One condensin II complex and one H4K20me1 mark are counted once through
every state: docked, CDK1-marked, PLK1-marked, and back to free complex
plus free mark. Each kinase step spends one ATP for one ADP from the
shared pool; the PLK1 phosphate returns first, taking the complex back to
the marked state, and the CDK1 phosphate returns with release, which lumps
dissociation and dephosphorylation into one step as l10_cdca5_cdk1 lumps
its removal. Both phosphates reach the shared cytosolic pool. Both kinases
are retained. Nothing here creates or retires condensin II, whose assembly
and subunit turnover its owner leaves unresolved.

Change made in another owner's file: l07_condensin_ii now shares its docked
pool. Its own release and this CDK1 mark both draw on it, and a pool two
components spend needs one policy, declared with the stock. No import of
this module is added there, so nothing points back here.

Comparison, once execution returns: at a mitotic gate of 1 and a supplied
H4K20me1 pulse, raise the nuclear CCNB1:CDK1 pair with the PLK1 cohort
empty and then full, and follow docked, marked and PLK1-marked condensin
II, free H4K20me1, L3MBTL1 bridges and the ATP debit. With PLK1 empty the
complex should stall in the marked state, which is the licence without the
second kinase. Then vary the marked release rate to see how much of the
retention is the assumption and how much is the branching.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l04_rnmt_t77 import pair as nuclear_cdk1
from runs.contributions.l06b_phf8_cdk1 import Cdk1Marking
from runs.contributions.l07_condensin_ii import free as condensin, held
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class PoloTransfer(Cdk1Marking):
    source = (
        "PMID 21498573: PLK1 is recruited to condensin II only once CDK1 "
        "has marked CAP-D3, and then phosphorylates further subunits. The "
        "recruitment itself is lumped into this rate, which is why PLK1 "
        "appears nowhere else here and acts on no unmarked state. Same "
        "borrowed 1/(U² T) scale and one phosphate per step as the CDK1 "
        "mark, following l10_cdca5_cdk1 for the same kinase pair. PLK1 is "
        "read and retained, from l01_gravin's optional cohort."
    )


class PoloMarkRemoval(Component):
    source = (
        "No phosphatase is identified for this step. Borrow the 1/T lumped "
        "removal scale l10_cdca5_cdk1 takes from l01_sgo1 and return the "
        "PLK1 phosphate first, leaving the complex in the CDK1-marked "
        "state, which is the state PLK1 can act on again."
    )
    loaded: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    remove = cycle(
        rate=turnover * loaded,
        per_cycle=[move(1, loaded, primed), form(1, pi)],
        publish_extent=True,
    )


class LicensedRelease(Component):
    source = (
        "PMID 21498573, the initial phase of condensation needs the mark, "
        "which is a complex that stays on chromatin. Assume 0.1/T, "
        "fivefold slower than the 0.5/T l07_condensin_ii gives the unmarked "
        "complex; no residence time is measured and the factor is a "
        "placeholder. Dissociation and removal of the CDK1 phosphate are "
        "lumped into one step, as in l10_cdca5_cdk1: the intact mark and "
        "the free complex come back and the phosphate goes to the shared "
        "pool."
    )
    primed: Stock = reads_amount(U)
    assembly: Stock = reads_amount(U)
    mark: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    release = parameter(0.1 / T, nonnegative=True)
    let_go = cycle(
        rate=release * primed,
        per_cycle=[spend(1, primed), form(1, assembly), form(1, mark), form(1, pi)],
        publish_extent=True,
    )


# Two new states of a complex that already exists, both on the mark. No
# supply and no loss: condensin II is neither made nor retired here.
primed = cell.stock(nucleus, "condensin_ii_h4k20me1_cdk1", U)
loaded = cell.stock(nucleus, "condensin_ii_h4k20me1_cdk1_plk1", U)
parts: tuple[Component, ...] = (
    Cdk1Marking(kinase=nuclear_cdk1, substrate=held, marked=primed,
                atp=atp_c, adp=adp_c).named("l06b_ncapd3_cdk1_marking"),
    PoloTransfer(kinase=plk1, substrate=primed, marked=loaded,
                 atp=atp_c, adp=adp_c).named("l06b_ncapd3_plk1_transfer"),
    PoloMarkRemoval(loaded=loaded, primed=primed,
                    pi=phosphate_c).named("l06b_ncapd3_plk1_mark_removal"),
    LicensedRelease(primed=primed, assembly=condensin, mark=h4k20me1,
                    pi=phosphate_c).named("l06b_ncapd3_licensed_release"),
    # The CDK1-marked state is drawn on by the PLK1 step and by release,
    # so it needs a shared ceiling; the PLK1-marked state has one consumer.
    Access(pool=primed).named("l06b_condensin_ii_primed_access"),
)
start: dict[Stock, Quantity] = {primed: 0 * U, loaded: 0 * U}
