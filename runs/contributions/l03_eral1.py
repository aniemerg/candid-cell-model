"""UP-O75616. ERAL1 holds the pre-small subunit until GTP release.

UniProt O75616 (2026_04, read): matrix and inner membrane, "Probable
GTPase that plays a role in the mitochondrial ribosomal small subunit
assembly", with ribosomal small subunit binding (GO:0043024, IDA, PMID
20604745) and involvement in small subunit assembly (GO:0180026, IDA,
PMID 36482135). Entry references PMIDs 20430825, 20604745 and 28449065,
read here only as the entry lists them.

The cell assembles the small subunit in two places: l03_mrps10 builds
the particle from a scaffold with MRPS10 and MRPS33, and l03_nsun4 takes
an unmodified 12S particle through its C841 mark toward METTL17. No
assembly GTPase touched that particle.

Here free ERAL1 binds the unmodified pre-SSU, and release costs one
matrix GTP, returning the particle and the free protein. The bound
particle is out of reach of NSUN4 while held, so it is a reservoir
rather than a step.

Another component sees two couplings. With little matrix GTP, or much
ERAL1, particles sit bound and the C841 mark, METTL17 loading and the
downstream subunit supply all slow, so mitochondrial translation has
fewer small subunits. ERAL1's GTP comes from the pool that mtIF2, the
elongation and recycling factors, MTG2 with its TUFM step, AK3 and the
succinate-CoA ligases share, so holding particles also spends the
nucleotide those steps need.

The pre-SSU cohort starts empty in l03_nsun4, so the default cell is
unchanged. Whether release in cells needs hydrolysis is called probable
in the entry, so it is modeled that way and labeled assumed; the
alternative, spontaneous release, is the rate with GTP set aside.
Particles and protein are conserved across free and bound forms. One
GTP per release and no phosphate accounting beyond the shared pools.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_nsun4 import unmarked
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class SubunitHold(Component):
    source = (
        "UniProt O75616 for the binding and the assembly role; no rate "
        "is given there and none is taken. Assumed: one ERAL1 per "
        "particle, 1/(U T) capture and 1/T release at saturating GTP "
        "with a 1 U midpoint, the scale the other matrix ribosome "
        "factors use in l03_mtg2 and l03_gtpbp6, and one GTP hydrolysed "
        "per release. Both partners return on release. Hydrolysis on "
        "release is the entry's probable GTPase read as a requirement."
    )
    factor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=capture * factor * particle,
                 per_cycle=[spend(1, factor), move(1, particle, held)], publish_extent=True)
    let_go = cycle(rate=release * held * gtp / (half + gtp),
                   per_cycle=[move(1, held, particle), form(1, factor), move(1, gtp, gdp),
                              form(1, pi)], publish_extent=True)


free = cell.stock(matrix, "free_eral1", U)
held = cell.stock(matrix, "eral1_pre_ssu", U)
# ERAL1 (UniProt O75616, GO:0043024) supplies the matrix pool read by SubunitHold.
# Combine matrix entry and maturation into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ERAL1", free, 0.05 * U / T,
    source='Assume matrix delivery balancing loss at 1 U free factor.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    SubunitHold(factor=free, particle=unmarked, held=held, gtp=gtp, gdp=gdp,
                pi=phosphate).named("l03b_eral1_pre_ssu_hold"),
    Access(pool=free).named("l03b_free_eral1_access"),
    Access(pool=held).named("l03b_eral1_pre_ssu_access"),
    # Niu PMID 35579278 EV2 Tab3 row 2637: 1.34e4 copies per hepatocyte,
    # total protein, not mapped to U. Start one unit, as for the other
    # assembly factors here.
    *expression_birth.parts,
    degradation(free, 0.05 / T, source="Borrow the 20 T free lifetime of the other matrix assembly factors."),
)
# The pre-SSU particle, matrix GTP, GDP and phosphate keep their owners'
# policies in l03_nsun4, l12_mocs1, l03_mto1 and l10_respiration.
# Illustrative: pulse pre-SSU particles and compare the C841 mark and
# METTL17 loading at high and low matrix GTP.
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
start.update(expression_birth.start)
