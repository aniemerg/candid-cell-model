"""Q00059, PMID 24413562. Human mitochondrial initiation complex.
Use a distinct accessible light-strand promoter cohort and one
TFAM, POLRMT and TFB2M per occupied initiation site. Count early release separately from delivery of the Glu-ND6
segment. R-HSA-9986307 and PMID 27903899 support a stable
TFAM-POLRMT complex on LSP. Select that recruitment order only.
The low-nM affinity from purified binding does not set a rate
in U. No replication primer function assigned to short RNAs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l03_tfam import free
from runs.contributions.l03_tfb1m import minor
from runs.contributions.l03_slc25a36 import polrmt
from runs.contributions.l03_mterf1 import approaching, occupied as roadblock, silent, vacant
from runs.contributions.l03_light_glu import primary
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LightInitiation(Component):
    source = (
        "Borrow TFAM packaging slopes. Separate polymerase and factor "
        "recruitment at one T each at unit stocks. Assume "
        "one T to disengage from promoter TFAM, then 2 T transit "
        "to MTERF1. Buffer NTPs beyond the first two. "
        "Count only the Glu-ND6 segment passed during transit."
    )
    site: Stock = reads_amount(U)
    tfam: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    opener: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    elongating: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * site * tfam,
                 per_cycle=[move(1, site, occupied), spend(1, tfam)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[move(1, occupied, site), form(1, tfam)])
    recruit = cycle(rate=binding * occupied * polymerase,
                    per_cycle=[move(1, occupied, docked), spend(1, polymerase)], publish_extent=True)
    unbind = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, occupied), form(1, polymerase)])
    # R-HSA-9986213, PMIDs 29149603 and 27903899. Distinguish
    # engagement from DNA opening. Assume the same off rate as
    # POLRMT and one T for melting. No separate ATPase debit.
    melt = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * docked * opener,
                    per_cycle=[move(1, docked, closed), spend(1, opener)], publish_extent=True)
    reject = cycle(rate=release * closed,
                   per_cycle=[move(1, closed, docked), form(1, opener)])
    open_lsp = cycle(rate=melt * closed,
                     per_cycle=[move(1, closed, complexed)], publish_extent=True)
    # R-HSA-9985667, PMC12313275. Select ATP initiation with
    # normal extension and no slippage. The first two positions
    # consume two ATP, retaining one triphosphate and releasing
    # one PPi. Scale by time per incorporated base at 3 U ATP.
    initiate = parameter(2.5 / (9 * U * U * T), nonnegative=True)
    first_bond = cycle(rate=initiate * complexed * atp * atp,
                       per_cycle=[move(1, complexed, two), spend(2, atp),
                                  form(1, diphosphate)], publish_extent=True)
    # R-HSA-9985666, PMID 40712587. Leave TFAM on DNA after
    # disengagement. Count only initiation PPi from buffered NTPs.
    # The initiating nucleotide retains its triphosphate. Select
    # eight of the observed 8-9 nt range, with constant mean time
    # per nucleotide. No extra promoter required for extension.
    start_run = cycle(rate=(5 / 3) * escape * two,
                      per_cycle=[move(1, two, occupied), form(1, five),
                                 form(3, diphosphate)], publish_extent=True)
    extend = cycle(rate=(5 / 3) * escape * five,
                   per_cycle=[move(1, five, elongating), form(1, opener),
                              form(3, diphosphate)], publish_extent=True)
    traverse = cycle(rate=transit * elongating,
                     per_cycle=[move(1, elongating, late), form(1, transcript)], publish_extent=True)


class TefmElongation(Component):
    source = (
        "Q96QE5, PMC4357710 human in vitro elongation. Resolve "
        "one TEFM dimer per escaped polymerase after TFB2M release. "
        "Assume equal early termination and passage hazards without "
        "TEFM. Model complete suppression of early release while "
        "bound as a limiting case. Keep 2 T transit for both."
    )
    factor: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    assisted: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    clear: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    barrier: Stock = reads_amount(U)
    arrested: Stock = reads_amount(U)
    beyond: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    stop = parameter(0.5 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    terminate = cycle(rate=stop * early,
                      per_cycle=[move(1, early, released), form(1, short)], publish_extent=True)
    engage = cycle(rate=binding * factor * early,
                   per_cycle=[move(1, early, assisted), spend(1, factor)])
    # R-HSA-9986199 and PMID 20550934. Retain one dimer up to
    # termination. Assume the same encounter and bypass residence
    # as unassisted POLRMT in l03_mterf1. DNA-bound MTERF1 stays
    # in place after each brief occupied-site collision.
    recovery = parameter(0.25 / T, nonnegative=True)
    traverse = cycle(rate=transit * assisted,
                     per_cycle=[move(1, assisted, contact), form(1, transcript)],
                     publish_extent=True)
    # R-HSA-9986204. Assume one T to release the arrested complex,
    # matching MTERF1 residence. Return the still DNA-bound factor
    # to its own dissociation step. Prevent concurrent occupancy.
    dissociate = parameter(1 / T, nonnegative=True)
    blocked = cycle(rate=binding * contact * barrier,
                    per_cycle=[move(1, contact, arrested), spend(1, barrier)], publish_extent=True)
    release_all = cycle(rate=dissociate * arrested,
                        per_cycle=[move(1, arrested, released), form(1, factor),
                                   form(1, barrier)], publish_extent=True)
    # A site holding unphosphorylated MTERF1 does not stop the
    # polymerase (PMID 15087485), so it is passed like a clear one.
    bypass = cycle(rate=binding * contact * (clear + silent),
                   per_cycle=[move(1, contact, beyond)], publish_extent=True)
    finish = cycle(rate=recovery * beyond,
                   per_cycle=[move(1, beyond, released), form(1, factor)])


arrested = cell.stock(matrix, "mterf1_arrested_tefm_polrmt", U)
contact = cell.stock(matrix, "tefm_polrmt_at_mterf1", U)
beyond = cell.stock(matrix, "tefm_antisense_rrna_polrmt", U)
two = cell.stock(matrix, "tfam_lsp_polrmt_tfb2m_two_nt", U)
five = cell.stock(matrix, "polrmt_tfb2m_five_nt", U)
closed = cell.stock(matrix, "tfam_lsp_polrmt_tfb2m_closed", U)
docked = cell.stock(matrix, "tfam_lsp_polrmt", U)
factor = cell.stock(matrix, "free_tefm_dimer", U)
assisted = cell.stock(matrix, "tefm_light_elongating_polrmt", U)
short = cell.stock(matrix, "short_light_strand_rna", U)
site, occupied, complexed, elongating = (
    cell.stock(matrix, name, U) for name in (
        "accessible_lsp", "tfam_lsp", "tfam_lsp_polrmt_tfb2m", "light_elongating_polrmt",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=docked).named("lsp_opening_access"),
    Access(pool=closed).named("tfb2m_opening_access"),
    LightInitiation(atp=atp_m, two=two, closed=closed, five=five, diphosphate=ppi, docked=docked, site=site, tfam=free, occupied=occupied, polymerase=polrmt, opener=minor,
                    complexed=complexed, elongating=elongating, late=approaching, transcript=primary),
    TefmElongation(factor=factor, early=elongating, assisted=assisted, released=polrmt,
                   short=short, arrested=arrested, contact=contact, clear=vacant, silent=silent, barrier=roadblock,
                   beyond=beyond, transcript=primary),
    Access(pool=roadblock).named("occupied_mterf1_access"),
    Access(pool=contact).named("tefm_mterf1_access"),
    Access(pool=elongating).named("light_polrmt_access"),
    Access(pool=factor).named("tefm_dimer_access"),
    synthesis(factor, 0.05 * U / T, source="Assume balanced delivery of unit active dimers."),
    degradation(factor, 0.05 / T, source="Use POLRMT lifetime for unbound TEFM."),
    Access(pool=occupied).named("tfam_lsp_access"),
    # TFAM binding here and MTERF3 occlusion in l03_mterf3 both draw on
    # the accessible promoter.
    Access(pool=site).named("accessible_lsp_access"),
    Access(pool=minor).named("tfb2m_initiation_access"),
    Access(pool=polrmt).named("polrmt_initiation_access"),
)
# Compare Glu processing and available polymerase as TFAM varies.
# Site total includes occupied, docked, closed, complexed and two, each protecting
# one TFAM. Limiting TFB2M can now withhold POLRMT from MRPL12
# without making the Glu-ND6 transcript.
start: dict[Stock, Quantity] = {s: 0 * U for s in (occupied, docked, closed, complexed, two, elongating)}
# One accessible LSP per MTERF1 site and per HSP1 in l03_hsp, as on
# one genome. Illustrative cohort. Idle until free TFAM is supplied.
start[site] = 1 * U
# Closed, open, two-base and five-base states each
# withhold one TFB2M from the minor 12S methylation route.
# Compare short RNA and Glu-ND6 output across TEFM amounts.
# Each assisted state holds one POLRMT and two TEFM chains.
# Slower extension retains TFB2M and POLRMT in five, reducing
# TEFM substrates. PPA2 receives four PPi per five-base RNA and
# three further PPi per committed eight-base RNA.
# At equal entry less bound MTERF1 prolongs TEFM sequestration
# downstream, reducing dimer availability for subsequent rounds.
# Each arrested unit also retains one MTERF1 site and monomer.
# Slower release reduces available POLRMT for subsequent initiation.
start.update({arrested: 0 * U, contact: 0 * U, beyond: 0 * U})
start.update({five: 0 * U, factor: 1 * U, assisted: 0 * U, short: 0 * U})
