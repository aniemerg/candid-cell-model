"""Cyclin A:CDK2 marks the activator while it sits on the APC/C.

R-HSA-174079, "Phosphorylation of Cdh1 by Cyclin A:Cdk2", in Regulation of
APC/C activators between G1/S and early anaphase. The event lists the core
subunits ANAPC1, ANAPC2, ANAPC10, ANAPC11, ANAPC15 and ANAPC16 in both its
input and its output, so the substrate is not free CDH1: it is the assembled
APC/C-CDH1 ligase, and the product is the same complex with the activator
phosphorylated. The catalyst is cyclin A:CDK2.

What this adds that the cell does not have. Three pieces of this reaction
were already here and none of them joined up.

- l09_fzr1 owns the assembled APC/C-CDH1 ligase (active_apc_fzr1) and
  everything it ubiquitinates: late cyclin B, the displaced CDC20 it
  disposes of, and the Aurora A that l09_fbxl7 supplies.
- l09_fzr1_auto owns the phosphorylated APC/C-CDH1 complex
  (apc_phospho_fzr1_ub0) and its self-ubiquitination and destruction,
  R-HSA-174057. Its own header says the phosphorylated complex is
  "supplied separately" and makes "no new kinase assignment": the pool
  starts at zero and nothing in the cell produces it, so that whole
  branch, three Ub transfers, proteasome delivery, ubiquitin recovery and
  the phosphorylated core returned to l09_cdc27's CDC20-accessible pool,
  is unreachable. This reaction is its missing producer.
- l05_a2cdk2 owns the nuclear cyclin A2:CDK2 pair (cyclin_a2_cdk2), whose
  only client so far is p27 and its SKP2 tagging. This is the kinase the
  event names, and it now has a second substrate.

So no stock is declared here. One existing transition is added between
pools three other modules already own, and it is what makes the activator's
own destruction branch run.

What another component sees. Every substrate of l09_fzr1 reads the active
ligase directly, so raising nuclear cyclin A2:CDK2 lowers that ligase and
spares late cyclin B, displaced CDC20 and Aurora A. That is the result the
event's own reference reports: cyclin-A-dependent rearrangement of the APC
is what lets cyclin B1 accumulate (Lukas et al., Nature 1999;401:815-8,
PMID 10548110, verified at NCBI; human cells, E2F- and cyclin-A-dependent).
Downstream of the product, l09_fzr1_auto now runs: the marked complex is
tagged with three Ub by UBE2C then UBE2S twice, drawing on the charged E2
pools l09_fzr1 owns, delivered to the nuclear proteasome slots of l09_spop,
its ubiquitin returned to l09_uba6, and the phosphorylated core handed back
to l09_cdc27's pool, from which CDC20 can reload it. The activator is
destroyed rather than recycled on this route, which is the difference from
l06b_fzr1_dissociation below.

Conditional on cell state. The rate is proportional to the nuclear cyclin
A2:CDK2 pair, which l05_a2cdk2 starts at zero and builds only when free
cyclin A2 enters the nucleus and finds competent CDK2. With no cyclin A
there is no marking and the ligase stays on, which is the G1 state. The
switch is therefore carried by the cyclin, not by a parameter.

Evidence
- Event reference PMID 10548110 (Lukas, Sorensen, Kramer et al., Nature
  1999;401:815-8), verified at NCBI: cyclin-A-dependent rearrangement of
  the anaphase-promoting complex is required for cyclin B1 accumulation in
  human cells. Used for the direction of the effect and for the downstream
  readout, not for a rate.
- PMID 10793135 (Kramer, Scheuringer, Podtelejnikov, Mann, Peters, Mol
  Biol Cell 2000;11:1555-69), verified at NCBI: mitotic regulation of the
  APC activators CDC20 and CDH1; CDH1 carries several CDK consensus sites
  and CDK phosphorylation opposes its productive association with the
  APC/C. Used for the molecular form, one lumped mark standing for several
  sites.
- Packet copy numbers, Niu et al., PMID 35579278, EV2 Tab3, primary human
  hepatocytes, total copies per cell: ANAPC1 1.35e4, ANAPC2 2.27e4,
  ANAPC10 7.13e5. Context only. No amount is taken from them: they are
  whole-cell totals in a non-cycling primary cell, they do not resolve the
  nuclear assembled fraction, and ANAPC10 sits two orders above the other
  two, as expected for a subunit that is not exclusive to this complex.
  The complexes here keep the amounts their owners set.

Measured, borrowed, assumed
- Measured: that cyclin A activity rearranges the APC/C and is needed for
  cyclin B1 to accumulate (PMID 10548110); that CDK phosphorylation of CDH1
  opposes its association with the APC/C (PMID 10793135).
- Borrowed: the 1/(U^2 T) CDK transfer scale and the one-ATP-per-mark form,
  from l05_cdc25a, l10_cdca5_cdk1 and l06b_fzr1_dissociation, which is how
  this cell writes a CDK mark. No kcat for CDH1 phosphorylation was found.
- Assumed: one representative phosphate for the several CDK consensus sites
  neither paper resolves into one decisive residue, the same choice
  l06b_fzr1_dissociation made; and that the marked complex stays assembled
  long enough to be the substrate of its own ubiquitination, which is what
  Reactome's separate output complex and R-HSA-174057 assert.
- Compartment. l09_fzr1 places the assembled ligase in the cytosol;
  l09_fzr1_auto places the phosphorylated complex, and l05_a2cdk2 the
  kinase, in the nucleus. The real interphase APC/C-CDH1 and this
  phosphorylation are nuclear, so the product and the kinase are placed
  correctly and the substrate follows its own owner. Rather than declare a
  third APC/C pool to make the compartments agree, this reaction spans the
  two placements and the discrepancy is recorded here; the honest reading
  is one nuclear complex that l09_fzr1 put in the wrong compartment.
- Not attempted: the parallel phosphorylation by cyclin A:CDK1
  (R-HSA-9929717, which l10_fzr1 applies to the free activator), EMI1
  inhibition, and the CDC20 arm. Each is its own event.

Relation to l06b_fzr1_dissociation. That module lumps phosphorylation and
release into one step driven by the mitotic cytosolic CCNB1:CDK1 pair, and
sends the activator to a free phospho pool it can be dephosphorylated out
of. Both fates of a marked activator are real and Reactome annotates both.
This is the earlier, G1/S-timed event with the kinase the event names, and
it takes the branch where the activator is destroyed on the complex instead
of recycled. Neither module redeclares the other's states and neither
imports the other, so the two routes compete for the same active ligase,
which is the intended behaviour.

Material. One APC/C and one activator are conserved across the step: an
assembled ligase is spent and one phosphorylated complex is formed, with
the same core and activator in it. Each mark spends one ATP for one ADP
from the shared cytosolic pool. The kinase is read and retained, so
l05_a2cdk2's p27 tagging is unaffected by it working here.

Comparison, once execution returns: with l09_fzr1's mitotic pulse supplied,
raise nuclear cyclin A2:CDK2 from zero through l05_a2cdk2's cyclin entry
and follow the active ligase, the phosphorylated complex and its three Ub
stages, retired FZR1, late cyclin B, displaced CDC20 and Aurora A, with the
ATP spent on marking. Cyclin B should be spared as the kinase rises, and
retired FZR1 should appear only when it is nonzero. Count one core and one
activator through every state in each case.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_a2cdk2 import active as ccna2_cdk2
from runs.contributions.l09_fzr1 import active as ligase
from runs.contributions.l09_fzr1_auto import stages as auto_stages
from runs.contributions.l10_exchange import adp_c, atp_c


class ActivatorMarking(Component):
    """APC/C-CDH1 + ATP -> APC/C-phospho-CDH1 + ADP, catalysed by CCNA2:CDK2."""

    source = (
        "Reactome R-HSA-174079 with its reference PMID 10548110 and "
        "PMID 10793135: cyclin A:CDK2 phosphorylates CDH1 while it is bound "
        "to the APC/C core, which is why the core subunits appear in both "
        "the input and the output of the event. Borrow the 1/(U^2 T) CDK "
        "transfer scale and one-ATP-per-mark form of l05_cdc25a, "
        "l10_cdca5_cdk1 and l06b_fzr1_dissociation; no kcat for CDH1 "
        "phosphorylation was found. One representative phosphate stands for "
        "the several CDK consensus sites neither paper resolves. The kinase "
        "is read and retained; one core and one activator per complex."
    )
    kinase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * ligase * atp,
        per_cycle=[spend(1, ligase), form(1, marked), move(1, atp, adp)],
        publish_extent=True,
    )


# No stock is declared here. The kinase belongs to l05_a2cdk2, the assembled
# ligase and its sharing policy to l09_fzr1, the phosphorylated complex and
# its starting amount of zero to l09_fzr1_auto, and ATP/ADP to l10_exchange.
parts: tuple[Component, ...] = (
    ActivatorMarking(kinase=ccna2_cdk2, ligase=ligase, marked=auto_stages[0],
                     atp=atp_c, adp=adp_c).named("l10b_ccna_cdk2_fzr1_mark"),
)
start: dict[Stock, Quantity] = {}
