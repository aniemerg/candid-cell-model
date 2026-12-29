"""MARCHF6 ubiquitinates droplet-free PLIN2 and sends it to the proteasome.

How the modified form's fate differs: the ubiquitinated form is the only
PLIN2 state in this cell with a first-order loss. The droplet-coated pool of
l09_plin2 keeps its existing fate and is not a substrate here, and the
soluble phospho-PLIN2-HSPA8 pool keeps its LAMP2A route; once tagged, a
molecule leaves that route for good. Protection is therefore positional:
PLIN2 bound to the droplet surface is not seen by the ligase, which is the
measured behaviour (Xu, Sztalryd and Londos, J Biol Chem 2005, post-
translational regulation of ADRP/PLIN2 by the ubiquitin-proteasome pathway
in mammalian cells: droplet-free PLIN2 is degraded by the proteasome while
droplet association stabilizes it). UniProtKB Q99541 (2026_04) PTM records
the ubiquitination and names MARCHF6 O60337 with PMID 30425097; the E3
identity and the direction come from there.

Which stock moves and what another component sees: the substrate is the
soluble phospho-PLIN2-HSPA8 pool of l09_plin2, which until now had one
draw, its docking at LAMP2A. Chaperone-mediated autophagy and proteasomal
disposal now compete for that one intermediate, so raising MARCHF6 lowers
LAMP2A docking and lysosomal delivery of PLIN2 without touching the droplet
cohort. That pool carries no `share` policy; with two draws it may want one,
and that policy belongs to its owner, l09_plin2, not to this module, which
adds no policy for a stock it does not declare.

Conservation across states: PLIN2 is conserved up to the proteasome. The
tagging step is a move of one PLIN2 out of the soluble pool into the tagged
pool, and it returns one HSPA8 to the free chaperone pool of l02_lamp2a,
since the tagged form is committed to the proteasome and no longer needs the
chaperone. Without that return the chaperone would be lost with its client.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * MARCHF6 (MARCH6, TEB4) is an ER-membrane RING E3 of the ERAD system,
    which is consistent with it acting on the cytosol-exposed, droplet-free
    form rather than on a coated droplet. No MARCHF6 stock existed in this
    cell; this module declares the active ligase pool, its effective supply
    and its loss, and owns all three. ASSUMED 1 U steady state from 0.1 U/T
    supply against 0.1/T loss, standing in for transcription, translation
    and membrane insertion, which no Translation here provides for this
    gene. No copy number for MARCHF6 is supplied with the annotation, so
    the amount is unknown, not zero.
  * The ligase is retained: it is a catalyst, consumed by nothing in the
    tagging cycle, and only its own first-order loss removes it.
  * Ubiquitin, E1 activation, E2 charging and chain length are NOT
    represented. No free cytosolic ubiquitin pool in this cell has a single
    owner, and the chain length on PLIN2 is unreported, so the tagging rate
    ABSORBS ubiquitin availability, the ATP spent on E1 charging and the
    number of ubiquitins per client. When a free ubiquitin pool gets one
    owner, an explicit spend of ubiquitin and of ATP belongs in this cycle
    and will make the step responsive to ubiquitin supply.
  * Rates: ASSUMED 1/(U T) effective tagging at unit ligase and substrate,
    BORROWED from the encounter scales used for the same soluble PLIN2
    cohort in l09_plin2 and l02_lamp2a, and an ASSUMED 0.5/T proteasomal
    loss of the tagged form, that is a 2 T mean dwell once marked, routed
    through the shared runs.protein_turnover degradation rather than
    through a private sink. Hepatocyte PLIN2 half-lives of 23.173 and
    25.388 h (MEASURED, PMID 29449567, Mathieson et al. Data 2 row 7276)
    are a gene-level average over droplet-bound and free forms and are NOT
    equated with T; the two forms differ by much more than the average
    implies, which is the point of this module. PLIN2 at 1.07e+05
    copies/cell in primary human hepatocytes (MEASURED whole-cell total,
    PMID 35579278, Niu et al. EV2 Tab3 row 8407) belongs to the owner of
    the PLIN2 states; ploidy and the droplet-bound fraction are unknown,
    not zero, so no amount is set here.
  * This module adds no second loss for any existing PLIN2 state, so the
    droplet and CMA routes behave exactly as before when MARCHF6 is absent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l09_plin2 import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MarchTagging(Component):
    """The ER ligase tags droplet-free PLIN2 and releases its chaperone.

    One soluble phospho-PLIN2-HSPA8 unit becomes one tagged PLIN2 and one
    free HSPA8. The ligase is retained. Droplet-coated PLIN2 is not an
    input, which is where the protection of the coated pool lives.
    """
    source = __doc__
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    tagging = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=tagging * ligase * substrate,
                 per_cycle=[spend(1, substrate), form(1, tagged), form(1, chaperone)],
                 publish_extent=True)


ligase = cell.stock(cytosol, "er_marchf6", U)
tagged = cell.stock(cytosol, "ubiquitinated_plin2", U)
parts: tuple[Component, ...] = (
    MarchTagging(ligase=ligase, substrate=soluble, tagged=tagged,
                 chaperone=hspa8).named("l11_marchf6_plin2_tagging"),
    Access(pool=ligase).named("l11_marchf6_access"),
    synthesis(ligase, 0.1 * U / T,
              source="Assumed effective MARCHF6 supply balancing 0.1/T loss at a 1 U ER pool."),
    degradation(ligase, 0.1 / T, source="Assumed 10 T ligase lifetime."),
    degradation(tagged, 0.5 / T,
                source="Assumed 2 T dwell from ubiquitination to proteasomal clearance, taken "
                       "through the shared turnover process. This is the only loss route added "
                       "for PLIN2, and it reaches the tagged form alone."),
)
# Both pools start empty of tagged client; the ligase starts at its assumed
# steady state so the comparison is MARCHF6 present against absent.
start: dict[Stock, Quantity] = {ligase: 1 * U, tagged: 0 * U}
