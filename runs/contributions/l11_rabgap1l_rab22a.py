"""RABGAP1L turns endosomal RAB22A-GTP back into RAB22A-GDP.

Which molecular state is produced: RAB22A-GDP, the inactive form, plus one
free phosphate. What changes for it: the GDP form no longer drives the
l11_rab22a sorting route, so the peripheral delivery of iron-depleted TFRC
with apo-transferrin that the active Rab22A pool carries loses its driver
as the GAP works. The Rab protein itself is conserved throughout: it moves
between the two nucleotide states declared by l11_rab22a and is never made
or destroyed here.

Source and fate of substrate: the gamma-phosphate of the GTP already bound
on Rab22A, loaded by the Rabex5/VPS9-type exchange that l11_rab22a owns, is
hydrolyzed and leaves as free phosphate in the shared cytosolic pool of
l10_nak. The GDP stays on the Rab, which is how l11_rab22a and the other
Rab modules in this cell account for the nucleotide, so no GDP is formed in
the free pool and nothing is counted twice. The enzyme is retained: the
complex returns the GAP after each turnover.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * RABGAP1L Q5R372, UniProtKB 2026_04 Function: a GTP-hydrolysis
    activating protein for RAB22A, converting active RAB22A-GTP to the
    inactive RAB22A-GDP form (MEASURED direction and specificity, PMID
    16923123). The same entry places it on PtdIns(3)P-positive early
    endosomes, recruited there by ANK2, where it inactivates RAB22A.
  * Recruitment is therefore modeled as a separate, reversible step rather
    than folded into catalysis: only the membrane-recruited GAP sees the
    endosomal Rab. ANK2 has no stock in this cell and the early-endosomal
    PtdIns(3)P pool has no single owner, so the recruitment term reads the
    Rab5-positive endosome pool of l08_mcc as the available platform and
    retains it: a peripheral protein binding a membrane does not consume
    it. That platform term ABSORBS ANK2 availability and PtdIns(3)P
    density, which are unknown here, not zero; when either gets an owner,
    it replaces the term and the conditionality becomes explicit.
  * TBC-domain GAPs accelerate Rab GTP hydrolysis by three to five orders
    of magnitude over the intrinsic rate through a dual-finger mechanism
    (MEASURED for the family, Pan, Eathiraj, Munson and Lambright, Nature
    2006, PMID 16855591, Gyp1 TBC domain with Rab33 in vitro). That is
    BORROWED across family members to justify an explicit GAP route
    dominating intrinsic hydrolysis; no RABGAP1L turnover number is
    available, so the 1/T complex turnover below is ASSUMED.
  * The shared PeripheralDelivery class that l11_rab22a instantiates
    already carries an effective 0.1/T hydrolysis which absorbs intrinsic
    hydrolysis together with whatever GAP activity was unassigned. This
    module makes the RABGAP1L share explicit and additive, so only the
    explicit part responds to RABGAP1L amount; the residual effective rate
    stays with its owner, and the overlap is bounded by that 0.1/T. The
    clean repair, lowering the effective rate once GAPs are named for each
    Rab using that class, belongs to the owner of l11_rab27b and is not a
    change this module should make for one Rab alone.
  * Abundance: RAB22A 8.51e+04 copies/cell in primary human hepatocytes
    (MEASURED whole-cell total, PMID 35579278, Niu et al. EV2 Tab3 row
    10030) belongs to l11_rab22a, which owns both nucleotide states and
    their starting amounts; it is a whole-cell total, and ploidy, the
    endosomal fraction and the GTP-loaded fraction are unknown, not zero.
    No count for RABGAP1L is supplied. Its free pool is held at an ASSUMED
    1 U steady state by effective supply and first-order loss standing in
    for transcription, translation and turnover, which no Translation in
    this cell provides for this gene.
  * BORROWED rates: 1/(U T) association and 0.5/T release for both the
    membrane recruitment and the GAP-Rab encounter, from the l11_relch
    tether scales; the enzyme-substrate form follows the Rab-GAP occupancy
    pattern of l11_tbc1d11 (RABGAP1 on Rab6A-GTP).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l08_mcc import early
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab22a import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomeRecruitment(Component):
    """Free RABGAP1L is recruited to the early endosome and released again.

    The endosome platform is read and retained, not spent: its number and
    fate stay with l08_mcc. Only the recruited pool is catalytically
    relevant, which keeps the inactivation conditional on there being an
    early-endosome surface to work on.
    """
    source = __doc__
    free: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    arrive = cycle(rate=association * free * platform,
                   per_cycle=[move(1, free, recruited)], publish_extent=True)
    leave = cycle(rate=release * recruited,
                  per_cycle=[move(1, recruited, free)], publish_extent=True)


class StimulatedHydrolysis(Component):
    """The recruited GAP binds RAB22A-GTP and completes the hydrolysis.

    Binding takes one recruited GAP and one active Rab into a complex;
    turnover returns the GAP unchanged, leaves the Rab in its GDP state and
    releases the gamma-phosphate. Unproductive release is kept so the GAP is
    not trapped when turnover is slow.
    """
    source = __doc__
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=binding * enzyme * substrate,
                   per_cycle=[spend(1, enzyme), move(1, substrate, complex)],
                   publish_extent=True)
    disengage = cycle(rate=release * complex,
                      per_cycle=[move(1, complex, substrate), form(1, enzyme)],
                      publish_extent=True)
    hydrolyze = cycle(rate=turnover * complex,
                      per_cycle=[spend(1, complex), form(1, enzyme), form(1, product), form(1, pi)],
                      publish_extent=True)


free = cell.stock(cytosol, "available_rabgap1l", U)
recruited = cell.stock(cytosol, "endosomal_rabgap1l", U)
bound = cell.stock(cytosol, "rabgap1l_rab22a_gtp", U)
parts: tuple[Component, ...] = (
    EndosomeRecruitment(free=free, platform=early, recruited=recruited).named("l11_rabgap1l_recruitment"),
    StimulatedHydrolysis(enzyme=recruited, substrate=active, complex=bound, product=inactive,
                         pi=phosphate_c).named("l11_rabgap1l_rab22a_gap"),
    # Recruitment and loss both draw on the free pool.
    Access(pool=free).named("l11_rabgap1l_access"),
    synthesis(free, 0.1 * U / T,
              source="Assumed effective RABGAP1L supply balancing 0.1/T loss at a 1 U free pool."),
    degradation(free, 0.1 / T,
                source="Assumed 10 T lifetime for the free GAP. Recruited and complexed "
                       "enzyme is protected, so no loss is taken from those states."),
)
# The free GAP starts at its assumed steady state; the endosomal and
# complexed states fill from it, so the inactivation is driven by
# recruitment rather than by a preplaced enzyme.
start: dict[Stock, Quantity] = {free: 1 * U, recruited: 0 * U, bound: 0 * U}


# RABGAP1L (UniProt Q5R372, GO:0005096) supplies the cytosol pool read by
# EndosomeRecruitment.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RABGAP1L", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

parts = (*parts, *shared_draws(recruited))
