"""R-HSA-5617431. Retinoic-acid-dependent licensing of the HOXA1 locus,
giving hoxa1_message its first producer inside the cell.

What was missing. l04_hoxa1 translates HOXA1 on shared ribosomes and pairs
it 1:1 with PBX1, and l04_hoxa3, l04_hoxb1, l04_znf335 and l04_pbx1_notch
all read those pools, but hoxa1_message starts at 0 U as an optional
injected pulse with no source. The annotated event is the chromatin step in
front of that gap.

The limiting partner and regulator. Two things gate it here. The incoming
partner is the preassembled RARalpha/RXRalpha heterodimer already declared
by l04_rxra (raralpha_rxralpha, whose single access policy stays in
l10_rara_sumo2): one receptor occupies one vacant HOXA1 response element,
through the same ReceptorBinding form and the same shared open/closed
chromatin gating the RARB2 element uses, so occupancy is conditional on
receptor supply and on accessibility rather than assumed. The regulator is
then KDM6A (shared active_kdm6a in runs.methylation, synthesis and
degradation owned there), which clears H3K27me3 from the silenced HOXA1
locus only where a response element is occupied: the licensing rate reads
both the demethylase and the occupied element, so with no receptor-occupied
RARE nothing is licensed even at full KDM6A. Assembled EZH2-PRC2
(ezh2_prc2) methylates a vacant licensed element back to silenced.

Material. The locus is a two-state cohort: one unit leaves silenced and
appears as a licensed element, or returns, with nothing created. The
receptor is spent from the shared pool into the occupied element and
returns to it on release, as in l04_rxra. Both the demethylase and PRC2 are
read, not consumed, so each catalyst is retained. Transcription draws the
shared productive Pol II pool against the ACTB and ALDH2 background and the
same implicit nucleotide source every other template here uses.

What another component sees. The licensed element fills hoxa1_message, so
HOXA1 translation, available_hoxa1, the HOXA1:PBX1 pair and everything the
four modules above read from them now move with retinoid receptor supply,
chromatin accessibility and KDM6A rather than with a hand-set message. It
also couples HOXA1 to the RARB2 element and the SUMO2 route, which draw the
same receptor pool: occupying one element leaves less receptor for the
others.

Evidence.
- PMID 17851529 (Lan et al., Nature 2007; human cells and C. elegans)
  measured UTX/KDM6A as an H3K27me3 demethylase whose loss blocks HOX
  activation, placing it upstream of this step.
- PMID 17761849 (Lee et al., Science 2007) measured that H3K27
  demethylation reduces polycomb recruitment and H2A ubiquitination, so
  clearance is treated as the licensing event; its global arm is already on
  the bulk h3k27 pools in runs.methylation.
- PMID 17185360 (Sessa et al., RNA 2007) measured loss of polycomb
  repression accompanying colinear HOX activation in human cells, which is
  why a silenced starting state and a re-silencing route are both kept.
- PMID 25101834 (Shpargel et al., PLoS Genet 2014) measured H3K27me3 loss
  in early embryonic development that does not require KDM6 demethylases.
  The enzymatic route modelled here is therefore one of at least two; a
  replication-coupled or dilution route is not represented, which the
  single licensing flow absorbs.
- ASH2L, DPY30 and RBBP5, the other annotated catalyst-group members, are
  H3K4 methylation subunits already owned as WRAD assembly in l07_ash2l and
  l07_rbbp5; NCOR1 is owned in l04_rbpj_ncor and AJUBA in l01_ajuba. None is
  re-declared, and no H3K4 or corepressor arm is added here.

Measured, borrowed, assumed. The demethylase identity and the polycomb
state of anterior HOX loci are measured, in human cell lines and model
embryos rather than in this cell type. Rates are borrowed unchanged so an
override propagates: the 0.3/T per 1 U of enzyme reference from the KDM6A
component (Hong et al., doi:10.1073/pnas.0707292104, purified UTX on core
histones), 0.5/(U T) from VariantMarking (Complex Portal CPX-2329), the
1/(U T) association and 0.5/T release of ReceptorBinding, and the MNT Pol II
completion weighting (PMC7029127). Requiring an occupied element as a
multiplicative factor in the licensing rate is an assumed form, not a
measured cooperativity; it is the minimal way to keep the step conditional
on retinoid signalling. The 0.01 U silenced cohort is the reporter-scale
locus weight used by l04_hoxb2, l04_hoxb3 and l04_mnt, and 0.001 U of vacant
element matches the RARB2 element of l04_rxra; both are assumed scales, not
copy numbers. Retinoic acid itself, ligand binding and coactivator exchange
are not re-modelled: the receptor pool is taken as the ligand-competent
form, as l04_rxra already assumes. The locus cohort is kept apart from the
bulk h3k27_methylated pool, which carries no locus identity, so the two are
not double-counted. HOXA1 is one anterior locus among the paralogs in this
event; no hindbrain patterning or embryonic outcome is inferred.

Illustrative, not a prediction, and untested: no run has exercised it.
Compare receptor supply present and withheld, KDM6A supply present and
stopped, and EZH2-PRC2 assembled or not, for the occupied HOXA1 element,
the licensed element, hoxa1_message, available_hoxa1 and the HOXA1:PBX1
pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_hoxa1 import message as hoxa1_message
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_rxra import ReceptorBinding, receptor
from runs.methylation import KDM6A_REFERENCE, kdm6a
from runs.nuclear_inventory import bound2 as ezh2_prc2, cell, nucleus
from runs.prc2_sites import VariantMarking


class RetinoidLicensing(Component):
    """Clear H3K27me3 from the HOXA1 locus only where a RARE is occupied.

    The KDM6A reference activity is reused unchanged; the occupied element
    enters as a multiplicative requirement so the step is zero without
    retinoid receptor occupancy. The demethylase and the occupied element
    are both read and retained; only the locus cohort moves.
    """

    source = (
        "O15550, PMID 17851529 and PMID 17761849 for the demethylase route; "
        "0.3/T per 1 U of enzyme inherited from runs.methylation.KDM6A. "
        "The occupancy requirement is an assumed form, not measured "
        "cooperativity. Absorbs the intervening methyl states and any "
        "demethylase-independent H3K27me3 loss (PMID 25101834)."
    )
    demethylase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    silenced: Stock = reads_amount(U)
    element: Stock = reads_amount(U)
    activity = parameter(0.3 / T, nonnegative=True)
    license = flow(
        source=silenced, target=element,
        rate=activity * (demethylase / KDM6A_REFERENCE) * occupied * silenced / (1 * U),
        publish_total=True,
    )


class HoxA1Template(MNTTemplate):
    source = (
        "Borrow the MNT Pol II completion weighting (PMC7029127) for the "
        "licensed HOXA1 locus against the ACTB and ALDH2 background, as the "
        "RARB2 template in l04_rxra does. Processing and export are folded "
        "into message arrival."
    )


# Four new stocks, all owned here, one declaration and one starting amount
# each: the silenced locus cohort, the vacant and receptor-occupied HOXA1
# response element, and the licensed element. The shared receptor pool and
# its access policy stay with l04_rxra and l10_rara_sumo2. The licensed
# element is read by the template and spent only by re-silencing, so it
# needs no policy of its own.
silenced = cell.stock(nucleus, "hoxa1_k27_silenced_locus", U)
vacant = cell.stock(nucleus, "hoxa1_rare_vacant", U)
occupied = cell.stock(nucleus, "hoxa1_rare_rar_rxr", U)
element = cell.stock(nucleus, "hoxa1_licensed_element", U)

parts: tuple[Component, ...] = (
    ReceptorBinding(free=receptor, vacant=vacant, bound=occupied,
                    opened=ac.opened, closed=ac.closed).named("l04b_hoxa1_rare_binding"),
    RetinoidLicensing(demethylase=kdm6a, occupied=occupied, silenced=silenced,
                      element=element).named("l04b_hoxa1_k27_licensing"),
    VariantMarking(catalyst=ezh2_prc2, unmarked=element,
                   marked=silenced).named("l04b_hoxa1_k27_silencing"),
    HoxA1Template(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=element, message=hoxa1_message).named("l04b_hoxa1_transcription"),
)
# Start the locus silenced at the reporter-scale weight with its element
# vacant at the RARB2 scale, so message is produced here, not injected.
start: dict[Stock, Quantity] = {
    silenced: 0.01 * U, vacant: 0.001 * U, occupied: 0 * U, element: 0 * U,
}
