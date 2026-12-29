"""The step that takes envoplakin out of the plaque and into the envelope.

Q92817 (EVPL, envoplakin), a component of the cornified envelope of
keratinocytes found at the cell junction and desmosome and in the
cornified envelope, with cadherin binding by high-throughput assay
(PMID 25468996) and peptide cross-linking by direct assay (PMID
10908733).

The physical step, and the partner it changes. Envoplakin sits in the
desmosomal plaque, where the cadherin contact places it, and peptide
cross-linking is what moves it: a transglutaminase forms an isopeptide
bond between it and an envelope acceptor site, which fixes it in the
cornified envelope and takes it out of the plaque for good. So the
step connecting this protein to cross-linking is the transfer itself,
and the partner that changes is the envelope acceptor site it
consumes. Following that product into a second mechanism: the acceptor
sites are the same finite pool that SPRR2D is cornified onto in
l09_sprr2d, so every envoplakin fixed is one site fewer for that
route, and the ammonia released joins the pool that l12_upb1 owns and
that every other isopeptide bond in the cell feeds.

Which enzyme, and why. The activated, calcium-bound TGM1 of l06_tgm1
is used, that module being the membrane-accessible envelope
cross-linker, and it is read as a catalyst and not consumed, so its own
activation cycle and the loricrin route it serves are untouched. The
calcium-bound TGM3 of l09_sprr2d is the alternative, and the record
does not choose between them; moving the contact onto that pool would
be a one-line change if a later record does.

What the plaque cohort absorbs. The cadherin contact is
high-throughput, with no cadherin named and no stoichiometry, so it is
not resolved into a complex: the plaque-associated pool declared here
stands for envoplakin held at the junction, and what its fixed supply
absorbs is the desmosomal cadherin, the periplakin it partners and the
keratin link that l01_dsc2 weighs against periplakin. Resolving that
contact, so that cross-linking visibly empties a named plaque, is the
obvious next step and the reason the pool is kept separate rather than
merged into a generic soluble precursor.

One way, and why that is right here. The isopeptide bond is not
reversed: no record gives a route back, and the cornified envelope is
the terminal structure of this cell type, so the cross-linked pool is a
destination rather than a cycling intermediate. That is also what makes
the supply of plaque envoplakin limiting, which is the thing a run can
vary.

Units and provenance. Measured: the cornified envelope and desmosome
localization and the peptide cross-linking (PMID 10908733, direct
assay); the cadherin binding (PMID 25468996, high-throughput).
Borrowed: the 0.5/(U^2 T) transfer of the l09_sprr2d cornification and
the l06_tgm1 linkage, with one ammonia per new bond and the enzyme
retained, so all three cross-links in the cell share one scale and a
revision reaches them together; two uses per T for a shared pool from
l09_turnover, including the policy this change adds to the acceptor
sites in l09_sprr2d; a 10 T lifetime for the free plaque cohort, the
scale those modules give their own free precursors. Assumed: one
acceptor site and one ammonia per envoplakin fixed, which follows the
single-bond accounting those modules use, and no cadherin
stoichiometry. No rate, affinity or envelope dimension is claimed.

Illustrative comparison, not a prediction. With the acceptor sites,
calcium and processed TGM1 of l06_tgm1 and l09_sprr2d supplied, give
plaque envoplakin at 0, 0.5 and 1 U and compare fixed envoplakin, free
acceptor sites, linked SPRR2D and ammonia released; the shared sites
should make the two substrates visibly compete. Then withhold calcium
to separate the substrate supply from the enzyme's activation.
Implemented and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_tgm1 import active as enzyme
from runs.contributions.l09_sprr2d import acceptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EnvelopeFixation(Component):
    source = (
        "PMID 10908733 gives envoplakin as a peptide cross-linking "
        "substrate, with no rate or stoichiometry. Borrow the "
        "0.5/(U^2 T) transfer of the l09_sprr2d cornification, one "
        "acceptor site and one ammonia per bond, and the enzyme "
        "retained, so this cross-link, that one and the l06_tgm1 "
        "linkage share one scale. The calcium-bound TGM1 is read and "
        "not consumed, so its activation cycle stays with its owner. "
        "One way: no record reverses the isopeptide bond, and the "
        "envelope is terminal here, so the fixed pool is a destination "
        "and the plaque supply is what limits it."
    )
    enzyme: Stock = reads_amount(U)
    plaque: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    fixed: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    link = cycle(rate=transfer * enzyme * plaque * site,
                 per_cycle=[move(1, plaque, fixed), spend(1, site), form(1, ammonia)],
                 publish_extent=True)


plaque = cell.stock(cytosol, "plaque_envoplakin", U)
fixed = cell.stock(cytosol, "cornified_envoplakin", U)
states = (plaque, fixed)
parts: tuple[Component, ...] = (
    # The plaque cohort is claimed by the cross-link and by its own loss, so
    # it takes the one policy of this file. The acceptor sites keep the policy
    # this change adds to their owner l09_sprr2d, the enzyme keeps its own
    # with l06_tgm1 and is only read here, and the ammonia pool keeps
    # l12_upb1's. The fixed pool is terminal and has no claim on it.
    Access(pool=plaque).named("l12b_plaque_envoplakin_access"),
    EnvelopeFixation(enzyme=enzyme, plaque=plaque, site=acceptor, fixed=fixed,
                     ammonia=ammonium).named("l12b_envoplakin_fixation"),
    synthesis(plaque, 0 * U / T,
              source="No EVPL translation in the cell yet. Optional differentiating "
                     "keratinocyte cohort standing for junction-held envoplakin; zero unless a "
                     "run supplies it, so existing cases are unchanged."),
    degradation(plaque, 0.1 / T,
                source="No measured EVPL half-life. Borrow the 10 T free lifetime l06_tgm1 and "
                       "l09_sprr2d give their own free precursors. Cross-linked envoplakin is "
                       "not retired: the bond is not reversed here."),
)
# Count one envoplakin across the plaque cohort and the cornified pool, one
# acceptor site consumed and one ammonia released per unit fixed, and the
# enzyme unchanged across the reaction.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
