"""R-HSA-9621385. EGR1 on the TRIB1 gene adds a second COP1 adaptor.

Measured. Adams 2017 (PMID 28076410, PC12 cells, 50 ng/ml NGF)
places Egr1 on the TRIB1 gene. Of 21 NGF-preferential genes carrying
predicted Egr sites within 5 kb upstream of the start, Egr1 ChIP
after 1 h of NGF put Trib1 among the highest % input values, with
its signal indistinguishable from the Myog negative control before
NGF. Egr1 protein peaks 1 h after NGF and falls to near basal by
6 h, and occupancy follows it, peaking at 1 h and declining through
4 h. Trib1 is one of five genes whose occupancy is still
significantly higher under NGF than EGF at 3 h, the difference the
paper attributes to sustained ERK. Mullenbrock 2011 (PMID 22065583)
is the screen that made TRIB1 one of 69 genes preferentially induced
2-4 h after NGF. TRIB1 carries several dispersed candidate Egr sites.

Also measured, for what TRIB1 then does. Yoshida 2013 (PMID
23884858, mammalian cells and murine marrow transplants) shows COP1
is the ubiquitin ligase for C/EBP-alpha and that Trib1, which
carries a COP1-binding motif, is required for the loss of C/EBP-
alpha; a ligase-dead COP1 abolishes the effect. Jamieson 2018 (PMID
30254053) and Murphy 2015 (PMID 26455797) solve TRIB1 with C/EBP-
alpha bound pseudosubstrate-like, 1:1, and show that C/EBP binding
triggers the allosteric change that releases the C-terminal COP1
motif. So client capture precedes ligase capture. The sibling
l12_trib2 assumed that order; for TRIB1 it is structural.

Not measured here: any transcription rate or fold at the gene, any
Egr1 knockdown at TRIB1, and any association or dissociation
constant in these units.

What is new. The cell had mobile nuclear EGR1 (l09_midn) with its
NAB2, EP300-reporter, own-gene and midnolin uses, and it had one
COP1 adaptor for C/EBP-alpha p42 (l12_trib2) arriving only as an
optional fixed delivery. It had no inducible adaptor. Join them.
One mobile EGR1 occupies a TRIB1 element. The occupied element
templates TRIB1 message from the shared Pol II completion share.
That message loads the shared ribosome pool and makes nuclear TRIB1
protein, so the adaptor is translated rather than supplied and no
effective synthesis is added beside it. TRIB1 then captures p42,
the pair captures a COP1 ligase, and one nuclear ubiquitin donor
package converts the ternary into tagged p42, returning both the
ligase and the adaptor. The tagged pool is l12_trib2's, so
TRIB1-tagged and TRIB2-tagged p42 queue for the same nuclear
proteasome slots and are processed by its existing owners.

What becomes limiting, and who sees it. At the gene, free EGR1:
every occupied element withholds one EGR1 from midnolin delivery to
the proteasome, from its own gene and from the NAB2 and EP300
sites. Downstream, free COP1 and the nuclear donor packages: as
TRIB1 accumulates, the c-Jun route of l09_cop1, the ETS2 route of
l12_cdk10 and TRIB2's own p42 route all see less free ligase and
fewer packages. C/EBP-alpha p42 itself falls, which the GATA2
contact of l07_gata2 and free p42 loss in l04_cebpa see. The
message also competes for ribosomes with every other template.

Borrowed. The 1/(U T) open-dependent capture and 2 T residence EGR1
has at its own gene (l04_egr1_auto) and at CDK5R1 (l07_egr1_cdk5r1).
The l04_mnt completion share per occupied element and its message
decay. The l12_trib2 sequential 1/(U T) capture, 0.5/T release and
1 T donor transfer. Translation completion is scaled by mass on the
l04_cebpa convention, 35.9 kDa at 1/T against UniProt Q96RU8 at 41.0
kDa, so 0.875/T. Free adaptor loss borrows the 10 T free-TRIB2 and
free-p42 scale; TRIB1's own lifetime is unknown here, not zero.

Assumed. One EGR1 per element, and one element equivalent for the
several dispersed candidate sites, which is a lumping choice and an
upper bound on how much one EGR1 can do at this gene. Rapid nuclear
entry of TRIB1 after translation, as l04_cebpa assumes for its own
products. 0.001 U of synthetic locus weight, the l04_nkx28 figure.
TRIB1's MEK1 and AKT contacts, its TRIB2 and p30 selectivity, and
NAB masking at this element are not represented and are unknown,
not zero.

Conditional on a stimulated cell that also runs the C/EBP-alpha
template: the element is present but EGR1, p42 and COP1 all start
at zero, so nothing happens without the NGF-like EGR1 input and a
myeloid message. Compare p42, tagged p42, free COP1 and c-Jun
tagging with and without an EGR1 pulse at a fixed CEBPA message.
Count one EGR1 and one element per occupied element, and one TRIB1,
one p42 and one ligase in each complex they form. The adaptor is
retained at every transfer. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l09_cop1 as cop, transcription as tx, translation as tr
from runs.contributions.l04_cebpa import p42
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_midn import mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_trib2 import TribCapture, TribTransfer, tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Trib1Site(PromoterBinding):
    source = (
        "R-HSA-9621385, PMID 28076410 (PC12, 50 ng/ml NGF, 1 h ChIP). One "
        "EGR1 per element. Borrow the open-dependent 1/(U T) capture and "
        "2 T residence EGR1 has at its own gene in l04_egr1_auto."
    )


class Trib1Output(MNTTemplate):
    source = (
        "PMID 22065583, direction only: TRIB1 is preferentially induced "
        "2-4 h after NGF. Borrow the l04_mnt completion share per occupied "
        "element. No measured rate or fold at this gene."
    )


vacant, bound, trib1, pair, ternary = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "trib1_egr_site_vacant", "trib1_egr_site_egr1", "nuclear_trib1",
    "trib1_cebpa_p42", "cop1_trib1_cebpa_p42",
))
message, inactive, engaged = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "trib1_message", "trib1_inactive_message", "trib1_ribosomes",
))
# Mobile EGR1 keeps its one policy in l09_midn, p42 in l12_trib2, the COP1
# ligase in l09_cop1, donor packages and proteasome slots in l09_spop and
# ribosomes in translation. Only the five stocks declared above take a
# policy here, and only the three with two spenders need one. Tagged p42
# is l12_trib2's pool, so its delivery and processing stay with that owner.
# Translation makes the adaptor, so no effective synthesis is added.
parts: tuple[Component, ...] = (
    Trib1Site(free=mobile, vacant=vacant, bound=bound, opened=ac.opened,
              closed=ac.closed).named("l07b_trib1_egr1_binding"),
    Trib1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("l07b_trib1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_trib1_message_decay"),
    # 372 aa, 41.0 kDa (UniProt Q96RU8) on the l04_cebpa mass convention.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=trib1,
                   turnover=(35.9 / 41.0) / T).named("l07b_trib1_translation"),
    TribCapture(scaffold=trib1, partner=p42, assembled=pair).named("l07b_trib1_client_capture"),
    TribCapture(scaffold=pair, partner=cop.ligase, assembled=ternary).named("l07b_trib1_cop1_capture"),
    TribTransfer(occupied=ternary, ligase=cop.ligase, adaptor=trib1,
                 package=cop.nuclear_donor, tagged=tagged).named("l07b_trib1_transfer"),
    *(Access(pool=s).named(f"l07b_trib1_access_{i}")
      for i, s in enumerate((trib1, pair, ternary))),
    degradation(trib1, 0.1 / T, source="Borrow the 10 T free-TRIB2 and free-p42 lifetime."),
)
# The element is genomic and present; the stimulus is what is conditional.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bound, trib1, pair, ternary, *cytosolic)},
}
