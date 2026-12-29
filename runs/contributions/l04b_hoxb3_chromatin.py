"""R-HSA-6810158. License the HOXB3 enhancer out of a silenced locus.

l04_hoxb3 already transcribes HOXB3 once MAFB:JUN and EGR2 occupy the
hoxb3_enhancer element, but that element starts at 0 U with no source: the
chromatin step in front of it is missing. The limiting incoming regulator
in this event is the H3K27 state of the locus, set by two enzymes this cell
already counts. KDM6A (shared active_kdm6a in runs.methylation, with its
synthesis and degradation owned there) converts a silenced HOXB3 locus unit
into an accessible enhancer element; assembled EZH2-PRC2 (ezh2_prc2, built
by runs.ezh1/shared_cell from free EZH2 and partner sets) methylates a
vacant element back to the silenced state. Material is accounted on both
sides as a two-state nucleosome cohort: one unit leaves one pool and
appears in the other, and both enzymes are read, not consumed, so each
catalyst is retained for further turns.

What another component sees. The accessible element feeds the existing
Hoxb3Binding capture of MAFB:JUN and EGR2, Hoxb3Template completion from
the shared productive Pol II pool, HostDelivery export, HOXB3 translation
on shared ribosomes and available_hoxb3. So stopping KDM6A supply, the
comparison runs.methylation already supports, now withholds the HOXB3
element itself, and assembling EZH2-PRC2 withdraws vacant elements again.
The effect stays conditional on cell state: with no active KDM6A nothing is
licensed, and with no assembled PRC2 nothing is re-silenced.

Evidence.
- PMID 17851529 (Lan et al., Nature 2007; human cells and C. elegans)
  measured UTX/KDM6A as an H3K27me3 demethylase whose loss blocks
  activation of posterior HOX genes, placing this enzyme upstream of HOX
  chromatin activation rather than beside it.
- PMID 17761849 (Lee et al., Science 2007) measured that H3K27
  demethylation reduces polycomb recruitment and H2AK119 ubiquitination,
  which is why clearance here is the licensing step and not a bystander;
  the global arm of that link is already modelled by PRC1 and PRDUB in
  runs.methylation on the bulk h3k27 pools.
- The catalytic forms are reused unchanged: the KDM6A component carries
  Hong et al. (doi:10.1073/pnas.0707292104, purified UTX on core histones,
  dose dependent) with the inherited 0.3/T reference per 1 U of enzyme, and
  VariantMarking carries Complex Portal CPX-2329 with 0.5/(U T). Both rate
  constants are illustrative, not converted from peptide kinetics.
- ASH2L, DPY30 and RBBP5, the other annotated inputs, are H3K4 methylation
  subunits and are already owned as WRAD assembly in l07_ash2l and
  l07_rbbp5; SUZ12 is inside the annotated PRC2 complex pool used here.
  Neither is re-declared.

Measured, borrowed, assumed. The demethylase identity and its requirement
for HOX activation are measured, in human cell lines and worm rather than
in one human cell type. The two rate constants are borrowed from the
existing H3K27 components so an override there propagates here. The
0.01 U silenced cohort is the reporter-scale locus weight that l04_hoxb2
and l04_hoxb3 already use for one effective enhancer opportunity; it is an
assumed scale, not a copy number. That only vacant elements are re-silenced
is assumed, consistent with PMID 17761849: occupied elements are protected
while bound. The locus cohort is kept separate from the bulk h3k27_methylated
pool rather than carved out of it, because that pool carries no locus
identity; the two are therefore not double-counted, and only the enzymes
are shared. Methyl donor, 2-oxoglutarate and the demethylation intermediates
stay outside this inventory, as in runs.methylation.

Illustrative, not a prediction, and untested: no run has exercised it.
Compare KDM6A supply present and stopped for the HOXB3 element, occupied
enhancer, HOXB3 message and available_hoxb3, with and without assembled
EZH2-PRC2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_hoxb3 as b3
from runs.methylation import KDM6A, kdm6a
from runs.nuclear_inventory import bound2 as ezh2_prc2, cell, nucleus
from runs.prc2_sites import VariantMarking


# One new stock, owned here: the silenced HOXB3 locus cohort. The accessible
# state is the existing hoxb3_enhancer element declared by l04_hoxb3, which
# keeps one declaration and one starting amount per pool. l04_hoxb3 carries
# the proportional Access policy for that element, now that binding and
# re-silencing both draw on it.
silenced = cell.stock(nucleus, "hoxb3_k27_silenced_locus", U)

parts: tuple[Component, ...] = (
    KDM6A(active=kdm6a, methyl=silenced, available=b3.site).named("l04b_hoxb3_k27_clearance"),
    VariantMarking(catalyst=ezh2_prc2, unmarked=b3.site, marked=silenced).named("l04b_hoxb3_k27_silencing"),
)
# Start the anterior locus silenced at the reporter-scale weight, so the
# accessible element is produced by demethylation rather than injected.
start: dict[Stock, Quantity] = {silenced: 0.01 * U}
