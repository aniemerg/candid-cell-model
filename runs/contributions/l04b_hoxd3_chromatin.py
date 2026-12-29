"""R-HSA-5617650. License the HOXD3 locus out of a silenced state and
transcribe it, so HOXD3 message has a source inside the cell.

What was missing. l04_hoxd3 already decays HOXD3 message, translates it on
shared ribosomes, turns the free factor over and spends available_hoxd3 on
the ITGA5 promoter, and l12_hoxd3_jag1 reads the same available_hoxd3 for
its JAG1 cis response. But hoxd3_message starts at 0 U with no producer:
every HOXD3 behaviour downstream depends on message injected by hand. The
annotated event is the chromatin step in front of that gap.

The limiting regulator and substrate. The incoming regulator in this event
is the H3K27 state of the locus, set by two enzymes this cell already
counts, and the limiting partner for the transcription that follows is the
shared productive Pol II pool the event itself annotates through its POLR2
subunits. KDM6A (shared active_kdm6a in runs.methylation, synthesis and
degradation owned there) converts one silenced HOXD3 locus unit into one
accessible element; assembled EZH2-PRC2 (ezh2_prc2, built by runs.ezh1 and
runs.shared_cell from free EZH2 and its partner sets) methylates a vacant
element back to the silenced state. Material is accounted on both sides as
a two-state nucleosome cohort: a unit leaves one pool and appears in the
other, and both enzymes are read rather than consumed, so each catalyst is
retained. The accessible element then weights a borrowed Pol II completion
share against the ACTB and ALDH2 background loci, consuming the same
implicit nucleotide source every other template in this cell uses.

What another component sees. The new message enters the existing
hoxd3_message pool, so HOXD3 translation on shared ribosomes, free-factor
degradation, ITGA5 promoter capture and the ITGA5 reporter in l04_hoxd3,
and the JAG1 cis-inhibitory pairing and ADAM10 stub route in
l12_hoxd3_jag1, all now respond to chromatin state and to Pol II
availability instead of to a hand-set message. The effect stays conditional
on cell state: with no active KDM6A nothing is licensed and no HOXD3 is
made; with no assembled PRC2 nothing is re-silenced; with the shared Pol II
pool unproductive the licensed element yields no message. The KDM6A supply
comparison runs.methylation already supports therefore now reaches the
HOXD3 locus and everything downstream of it.

Evidence.
- PMID 22879880 (Zha et al., PLoS One 2012) is the event's own annotated
  reference and dissects HOXD cluster genes in a human neuroblastoma
  system; it supports HOXD3 as a transcribed cluster gene with downstream
  consequences in human cells, not the rate used here.
- PMID 17851529 (Lan et al., Nature 2007; human cells and C. elegans)
  measured UTX/KDM6A as an H3K27me3 demethylase whose loss blocks
  activation of HOX genes, placing this enzyme upstream of HOX chromatin
  activation rather than beside it.
- PMID 17761849 (Lee et al., Science 2007) measured that H3K27
  demethylation reduces polycomb recruitment and H2AK119 ubiquitination,
  which is why clearance is treated as the licensing step; the global arm
  of that link is already modelled on the bulk h3k27 pools in
  runs.methylation.
- PMID 14610084 (Boudreau et al., J Biol Chem 2004) is the measured HOXD3
  to integrin alpha5 link that l04_hoxd3 already carries; it is cited here
  only to say which consumer the new message reaches, unchanged.
- EZH2 Q15910 and the POLR2B/C/D/F/G subunits annotated on the event are
  already owned elsewhere (nuclear_inventory ezh2_prc2 and the shared Pol
  II pools in runs.accessibility and runs.contributions.transcription);
  none is re-declared here.

Measured, borrowed, assumed. The demethylase identity and its requirement
for HOX activation are measured, in human cell lines and worm rather than
in this cell type. Both rate constants are borrowed unchanged from the
existing H3K27 components, so an override there propagates here: KDM6A
carries Hong et al. (doi:10.1073/pnas.0707292104, purified UTX on core
histones, dose dependent) with the inherited 0.3/T reference per 1 U of
enzyme, and VariantMarking carries Complex Portal CPX-2329 with
0.5/(U T). The Pol II completion weighting is borrowed from the MNT
template (PMC7029127) and the ACTB/ALDH2 background, as the ITGA5 reporter
in l04_hoxd3 already does. The 0.01 U silenced cohort is the reporter-scale
locus weight that l04_hoxb2, l04_hoxb3 and l04_mnt use for one effective
locus opportunity; it is an assumed scale, not a copy number. The POLR2C
abundance and POLR2B half-life in the packet are not used: they would
duplicate the existing Pol II pool and its existing loss, and hours are not
mapped to T. That only vacant elements are re-silenced is assumed,
consistent with PMID 17761849, so an element already read by the template
is not protected but a transcribing state is not tracked separately. The
locus cohort is kept apart from the bulk h3k27_methylated pool rather than
carved out of it, because that pool carries no locus identity; the two are
not double-counted and only the enzymes are shared. Methyl donor,
2-oxoglutarate and the demethylation intermediates stay outside this
inventory, as in runs.methylation. HOXD3 is one anterior locus among the
paralogs in this event; no hindbrain patterning or embryonic outcome is
inferred from it.

Illustrative, not a prediction, and untested: no run has exercised it.
Compare KDM6A supply present and stopped, and assembled EZH2-PRC2 present
and absent, for the licensed HOXD3 element, hoxd3_message, available_hoxd3,
ITGA5 promoter occupancy and the JAG1 cis pairs.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_hoxd3 import message as hoxd3_message
from runs.contributions.l04_mnt import MNTTemplate
from runs.methylation import KDM6A, kdm6a
from runs.nuclear_inventory import bound2 as ezh2_prc2, cell, nucleus
from runs.prc2_sites import VariantMarking


class HoxD3Template(MNTTemplate):
    source = (
        "Borrow the MNT Pol II completion weighting (PMC7029127) for the "
        "licensed HOXD3 locus against the ACTB and ALDH2 background, as the "
        "ITGA5 reporter in l04_hoxd3 already does. Processing and export are "
        "folded into message arrival. Absorbs initiation, capping and "
        "splicing into one effective completion share."
    )


# Two new stocks, both owned here: the silenced HOXD3 locus cohort and the
# accessible element licensed out of it. One declaration, one starting
# amount each. The accessible element is read by the template and spent only
# by re-silencing, so it needs no share policy of its own.
silenced = cell.stock(nucleus, "hoxd3_k27_silenced_locus", U)
element = cell.stock(nucleus, "hoxd3_locus_element", U)

parts: tuple[Component, ...] = (
    KDM6A(active=kdm6a, methyl=silenced, available=element).named("l04b_hoxd3_k27_clearance"),
    VariantMarking(catalyst=ezh2_prc2, unmarked=element, marked=silenced).named("l04b_hoxd3_k27_silencing"),
    HoxD3Template(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=element, message=hoxd3_message).named("l04b_hoxd3_transcription"),
)
# Start the locus silenced at the reporter-scale weight, so the accessible
# element and all HOXD3 message are produced here rather than injected.
start: dict[Stock, Quantity] = {silenced: 0.01 * U, element: 0 * U}
