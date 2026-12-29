"""CDK1 takes PHF8 off chromatin so H4K20me1 can survive into prophase.

R-HSA-2245218, "CDK1 phosphorylates PHF8", in Condensation of Prophase
Chromosomes, with CCNB1 P14635 as the catalyst group and PHF8 Q9UPP1 as
input and output. The cell has both sides and no link between them.
l07_phf8 owns the active nuclear PHF8 cohort and its K3K9 route, and
l07_phf8_k20 docks PHF8 on H3K4me3 and removes H4K20me1 from there, with a
note that says exactly what is missing: "No cell-cycle transition
inferred." l04_rnmt_t77 owns the nuclear mitotic CCNB1:CDK1 pair and uses
it on one substrate only. This is the reaction that joins them.

The question in two parts. Enzyme and form: the catalyst is CDK1 in complex
with cyclin B1, not CDK1 alone, and the substrate is PHF8 in two places at
once, the free nuclear enzyme and the H3K4me3-docked reader, because the
measured consequence is ejection from chromatin and that can only happen to
the docked form. Downstream, the phosphorylated form is distinguished by
what it can no longer do: it cannot dock on H3K4me3, so it stops erasing
H4K20me1. That mark is the substrate L3MBTL1 bridges nucleosomes with in
l07_l3mbtl1 and the product SETD8 installs, so sparing it is how this
reaction reaches condensation. The demethylase is not destroyed and not
inhibited in solution; it is removed from the mark, and the mark it was
holding is handed back intact.

Evidence
- Liu, Tanasa, Tyurina, Zhou, Gassmann, Liu, Ohgi, Benner, Garcia-Bassets,
  Aggarwal, Desai, Ng, Rose and Rosenfeld, Nature 466, 508 (2010), the
  event's reference PMID 20622854, "PHF8 mediates histone H4 lysine 20
  demethylation events involved in cell cycle progression". Measured in
  human cells: PHF8 is an H4K20me1 demethylase recruited through H3K4me3,
  it is phosphorylated at mitotic entry in a CDK1-dependent way, and it is
  released from mitotic chromatin. l07_phf8_k20 already cites this paper
  for the recruitment and the demethylation; what is added here is the
  mitotic half of the same result.
- l04_rnmt_t77, from PMC4781437, carries the nuclear mitotic CCNB1:CDK1
  pool, its shuttling and its unit-pool modification scale. That pool is
  read here as a retained catalyst, never consumed, and no second supply
  or shuttling is added: it stays that module's.

Measured, borrowed, assumed
- Measured: that CDK1 phosphorylates PHF8 at mitotic entry and that PHF8
  leaves mitotic chromatin.
- Borrowed: l04_rnmt_t77's 1/(U² T) kinase scale, its treatment of the
  nuclear pair as a shuttling cohort, and the shared ATP and ADP pools
  with one ATP per phosphate, as every kinase step in this cell does.
- Assumed: equal rates for marking the free enzyme and ejecting the docked
  one. The cited work does not separate the two, and whether CDK1 reaches
  PHF8 on chromatin or only after it releases is not resolved; equal rates
  say that both happen and nothing more. Also assumed: one representative
  phosphorylation, where the protein carries several CDK consensus sites,
  and a 0.1/T return to the unphosphorylated enzyme. No phosphatase is
  identified in the cited work, so that return is an effective rate
  standing for mitotic exit; it releases the phosphate to the shared
  cytosolic pool rather than retiring it with the protein, which is the
  other convention this cell uses, in l04_rnmt_t77. Both are the first
  values to replace.
- Not inferred: any effect on PHF8's H3K9me1/2 activity in l07_phf8. The
  phosphorylated form is kept out of the H3K4me3 docking route only, since
  that is the route the ejection result concerns. If phosphorylation also
  changed the free-enzyme K9 route, that would belong in l07_phf8.

Material and what another component sees
PHF8 is conserved throughout: marking moves one enzyme from the free pool
to the phosphorylated one, ejection takes one docked complex and returns
one H3K4me3 mark plus one phosphorylated enzyme, and the return sends it
back to the free pool, where l07_phf8's single loss owner still retires
it. Nothing creates or destroys the demethylase here. Each of the two
phosphorylations spends one ATP for one ADP from the shared pool, so the
mitotic kinase pulse competes for ATP with everything else that draws on
it, and the return releases one phosphate.

What other components see: the free PHF8 that l07_phf8_k20 needs for
docking falls, and the docked complexes themselves fall, so the H4K20me1
that complex was erasing stays methylated. That raises available H4K20me1
for L3MBTL1 bridging and compaction in l07_l3mbtl1 and lowers the
H4K20me0 that l07_prdm2 holds, which is the readout to follow. The pool
l07_phf8_k20 calls interphase is the right substrate for this: it is the
interphase-docked enzyme that mitotic entry has to clear.

Change made in another owner's file: l07_phf8_k20 now shares its docked
pool. Its own detachment and this ejection both draw on it, and a pool two
components spend needs one policy, declared with the stock. The free PHF8
pool already carries one, declared in that same file. No import of this
module is added there, so nothing points back here.

Comparison, once execution returns: with a PHF8 cohort and an H3K4me3
pulse supplied, raise the nuclear CCNB1:CDK1 pair from zero and follow free
PHF8, phospho-PHF8, docked PHF8, H4K20me1, H4K20me0, L3MBTL1 bridges and
the ATP debit. Count PHF8 once in each of its four states. Then repeat with
ejection switched off and marking left on, to separate clearing chromatin
from merely withdrawing the soluble enzyme.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_rnmt_t77 import pair as nuclear_cdk1
from runs.contributions.l07_phf8 import enzyme, me3
from runs.contributions.l07_phf8_k20 import bound
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class Cdk1Marking(Component):
    source = (
        "PMID 20622854. Direction and the CDK1 dependence are measured; no "
        "rate is. Borrow l04_rnmt_t77's 1/(U² T) unit-pool modification "
        "scale for the nuclear mitotic pair, which is read and retained. "
        "One representative phosphorylation stands for several CDK "
        "consensus sites, one ATP per phosphate, Mg buffered."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=activity * kinase * substrate * atp,
        per_cycle=[move(1, substrate, marked), move(1, atp, adp)],
        publish_extent=True,
    )


class ChromatinEjection(Component):
    source = (
        "PMID 20622854, release of PHF8 from mitotic chromatin. Same "
        "borrowed kinase scale as the free enzyme, since the cited work "
        "does not separate the two. The docked complex holds one enzyme "
        "and one H3K4me3 mark, as l07_phf8_k20 counts it, so ejection "
        "returns the mark intact and gives one phosphorylated enzyme."
    )
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    mark: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    eject = cycle(
        rate=activity * kinase * docked * atp,
        per_cycle=[spend(1, docked), form(1, mark), form(1, marked), move(1, atp, adp)],
        publish_extent=True,
    )


class PhosphateReturn(Component):
    source = (
        "No phosphatase is identified in PMID 20622854. Assume an "
        "effective 0.1/T return standing for mitotic exit, so the enzyme "
        "comes back to the free pool where l07_phf8 retires it, rather "
        "than accumulating in a state with no exit. One phosphate to the "
        "shared cytosolic pool."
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


# One new stock, the phosphorylated enzyme. No supply and no loss: it is
# made from and returned to the pool l07_phf8 owns.
marked = cell.stock(nucleus, "phospho_phf8", U)
parts: tuple[Component, ...] = (
    Cdk1Marking(kinase=nuclear_cdk1, substrate=enzyme, marked=marked,
                atp=atp_c, adp=adp_c).named("l06b_phf8_cdk1_marking"),
    ChromatinEjection(kinase=nuclear_cdk1, docked=bound, mark=me3, marked=marked,
                      atp=atp_c, adp=adp_c).named("l06b_phf8_cdk1_ejection"),
    PhosphateReturn(marked=marked, free=enzyme,
                    pi=phosphate_c).named("l06b_phf8_dephosphorylation"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
