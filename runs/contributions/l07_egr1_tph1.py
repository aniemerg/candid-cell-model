"""R-HSA-9621032. EGR1 at the TPH1 promoter raises 5-HTP supply.

Measured. Grasberger 2013 (PMID 24060757, human colonic material and
gel shift) locates an EGR-1 site in the TPH1 proximal promoter at the
common -347C/A variant rs7130929, and EMSA shows EGR-1 binds the
minor A-allele site with higher affinity than the major C-allele.
The paper is explicit that TPH1 is the rate-limiting enzyme of
enterochromaffin 5-HT synthesis. Its colonic TPH1 mRNA comparison
between genotypes did not reach significance, so the transcript
effect is a direction, not a measurement. Adams 2017 (PMID 28076410,
PC12, 50 ng/ml NGF) independently puts Egr1 on Tph1 by ChIP, as one
of the previously known Egr1 targets in the set, significant against
the Myog control at 1 h, and Tph1 is one of five genes whose
occupancy is still significantly higher under NGF than EGF at 3 h.
Mullenbrock 2011 (PMID 22065583) is the screen that made TPH1 one of
69 genes preferentially induced 2-4 h after NGF.

Not measured here: the affinity ratio between the two alleles, the
transcription rate or fold at the promoter, and the number of EGR-1
sites in the promoter beyond this one.

What is new, and what it feeds. The cell already runs peripheral
TPH1 (l05_tph1) with its measured catalytic domain constants, Trp
Km 22.8 and Ki 72 uM, BH4 Km 315 uM and oxygen Km 109 uM from PMID
19816759, but the enzyme arrived only as a fixed effective supply
with nothing behind it. Put EGR1 behind it. One mobile nuclear EGR1
(l09_midn) occupies the -347 element, the occupied element templates
TPH1 message off the shared Pol II completion share, and that
message scales the one existing supply of iron-loaded active TPH1.
No second source is added, and the supply keeps its one owner.

Active TPH1 then does what the existing code already says it does:
each turnover takes one cytosolic tryptophan, one BH4 and one
oxygen and gives one 5-HTP plus one pterin 4a-carbinolamine. So an
EGR1 pulse moves, in order, 5-HTP into DDC (l09_ddc), serotonin into
release (l11_serotonin_release), MAO-A oxidation (l10_maoa) and the
HTR2B, HTR2C and HTR3 receptors, and the carbinolamine into PCBD1
(l07_pcbd1) for pterin recycling. It also takes tryptophan away from
WARS1 tRNA charging (l06_wars1, the same pool TPH2 draws on), BH4
away from the other pterin-dependent hydroxylases, and oxygen from
the shared pool.

At the gene, free EGR1 is what becomes limiting: each occupied
element withholds one EGR1 from midnolin delivery, its own gene, the
NAB2 site, the EP300 reporter, CDK5R1, TRIB1 and the TF serum
response region.

Borrowed. The 1/(U T) open-dependent capture and 2 T residence EGR1
has at its own gene (l04_egr1_auto). The l04_mnt completion share per
occupied element and its message decay. The 0.001 U synthetic locus
weight of l04_nkx28. The 0.001 U message midpoint and the fractional
induction law used for NQO1 in l07_chd6 and for CDK5R1.

Assumed. One EGR1 per element. The allele knob is 1 for the major
C-allele and is raised for the minor A-allele; the direction is
measured by EMSA, the ratio is not, so it is left at 1 by default and
is the first thing to replace. The 0.1 U/T ceiling gives at most 1 U
active TPH1 against the enzyme's existing 0.1/T loss, illustrative.
The supply absorbs TPH1 translation, nuclear-free arrival and iron
loading, which is what l05_tph1 already counts in its active sites.
14-3-3 binding, which l02_th_ywhag represents for tyrosine
hydroxylase, and TPH1 phosphorylation are not represented here and
are unknown, not zero. The enterochromaffin, pineal and mast-cell
restriction of this gene is not imposed on the element.

Conditional on a cell that supplies the peripheral route: the
element is present, but EGR1, active TPH1, tryptophan, BH4 and DDC
all start where the existing modules put them, so an EGR1 pulse
raises 5-HTP only where the substrate and cofactor are there.
Compare active TPH1, 5-HTP, serotonin, free tryptophan and free BH4
with and without an EGR1 pulse at fixed tryptophan, and again at the
raised allele affinity. Count one EGR1 and one element per occupied
element. TPH1 keeps one supply and one loss, and is retained at
every turnover. Implemented and parsed only, not run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_tph1 as tph, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l09_midn import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Tph1PromoterSite(Component):
    source = (
        "R-HSA-9621032, PMID 24060757 (EMSA at rs7130929, -347C/A) and PMID "
        "28076410 (PC12 ChIP). One EGR1 per element. Borrow the "
        "open-dependent 1/(U T) capture and 2 T residence EGR1 has at its "
        "own gene in l04_egr1_auto. The allele factor is 1 for the major "
        "C-allele; EMSA puts the minor A-allele higher, by an unreported "
        "ratio, so raising this knob is the measured direction only."
    )
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    allele = parameter(1, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=allele * association * free * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, free), spend(1, vacant), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, vacant)],
    )


class Tph1Output(MNTTemplate):
    source = (
        "PMID 22065583, direction only: TPH1 is preferentially induced 2-4 h "
        "after NGF. Borrow the l04_mnt completion share per occupied element. "
        "No measured rate or fold at this promoter."
    )


class Tph1Delivery(Component):
    source = (
        "Scale the one existing l05_tph1 effective supply of iron-loaded "
        "active TPH1. Borrow the 0.001 U message midpoint used for NQO1 and "
        "CDK5R1. At most 0.1 U active enzyme/T, which against the existing "
        "0.1/T loss caps the pool near 1 U. Translation, arrival and iron "
        "loading are absorbed here; ribosome use is not itemised."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.1 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "tph1_egr_site_vacant", "tph1_egr_site_egr1",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "tph1_message", "tph1_inactive_message",
))
supply, = (p for p in tph.parts if isinstance(p, pt.Synthesis) and p.protein.key == tph.active.key)
# Mobile EGR1 keeps its one policy in l09_midn. Each stock declared here is
# drawn by a single component, and no other control acts on the TPH1 supply.
parts: tuple[Component, ...] = (
    Tph1PromoterSite(free=mobile, vacant=vacant, bound=bound, opened=ac.opened,
                     closed=ac.closed).named("l07b_tph1_egr1_binding"),
    Tph1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l07b_tph1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_tph1_message_decay"),
    Tph1Delivery(message=message, supply=supply.produce).named("l07b_tph1_induced_supply"),
)
# The promoter is genomic and present; EGR1 and the peripheral route are not.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bound, *cytosolic)},
}
