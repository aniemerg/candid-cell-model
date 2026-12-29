"""PSRC1 takes KIF2A onto spindle microtubules, where it removes more tubulin.

UPB-O00139-Q6PGN9 (UniProtKB 2026_04, O00139 SUBUNIT). PMID 18411309
(Jang 2008, J Cell Biol 181:255; human cell lines). DDA3, now PSRC1,
interacts with the depolymerase KIF2A in a microtubule-dependent
manner and recruits it to the mitotic spindle and spindle poles.
Depleting DDA3 raises steady-state spindle microtubules by lowering
spindle turnover and raising polymerization, like partial KIF2A
knockdown, and leaves unaligned chromosomes, less tension across
sister kinetochores and slower anaphase movement.

Consequence followed here. Free active KIF2A of l01_kif2a joins a
spindle PSRC1 and the pair shortens the shared microtubule polymer
faster than the free motor, returning dimers to the soluble pool that
IFT74 and regrowth draw on. KIF2A in the pair is out of reach of
TTBK2 marking, PLK1 marking at the mother centriole and the other
free-motor routes until it is released.

Both proteins are listed as cytoplasmic. The pair is placed on the
spindle lattice, which exists only in mitosis, so PSRC1 is a mitotic
input and absent by default. KIF2A hepatocyte copies (3.06e4, PMID
35579278 EV2 Table 3 row 1973) come from a mostly non-dividing tissue
and set no U here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif2a import active, adp_c, atp_c, phosphate_c, polymer, soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleRecruitment(Component):
    source = (
        "PMID 18411309, direction only. No affinity or rate is taken "
        "from it. Assumed: one KIF2A per PSRC1, 1/(U T) capture and "
        "2 T residence. Shortening by the pair at twice the free-motor "
        "1/(U^2 T) of l01_kif2a, with the same one effective ATP per "
        "released dimer. The factor two stands for better lattice "
        "access after recruitment and is replaceable. Accessible "
        "lattice is the proportional end proxy used there."
    )
    recruiter: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    join = cycle(
        rate=binding * recruiter * motor,
        per_cycle=[spend(1, recruiter), spend(1, motor), form(1, pair)],
        publish_extent=True,
    )
    part = cycle(
        rate=off * pair,
        per_cycle=[spend(1, pair), form(1, recruiter), form(1, motor)],
    )
    shorten = cycle(
        rate=activity * pair * lattice * atp,
        per_cycle=[move(1, lattice, dimer), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


recruiter = cell.stock(cytosol, "spindle_psrc1", U)
pair = cell.stock(cytosol, "spindle_psrc1_kif2a", U)
# Free KIF2A, polymer and ATP keep the policies their modules publish.
# The pair is drawn by this component alone. The PSRC1 pool gained a
# second consumer: l02b_asb7_psrc1 tags free PSRC1 for CRL5-ASB7
# degradation (PMID 27697924), so it gets the one finite proportional
# ceiling of its owner here, and motor recruitment and degradation share
# it instead of drawing on it independently.
parts: tuple[Component, ...] = (
    Access(pool=recruiter).named("l12b_spindle_psrc1_access"),
    SpindleRecruitment(recruiter=recruiter, motor=active, pair=pair, lattice=polymer,
                       dimer=soluble, atp=atp_c, adp=adp_c,
                       pi=phosphate_c).named("l12b_psrc1_kif2a_spindle"),
)
# Compare polymer, soluble tubulin and Ser135 marking at equal KIF2A as
# PSRC1 varies. Count the pair in both protein totals. Held KIF2A is not
# retired. Tubulin moves only between polymer and soluble. A closed PSRC1
# pulse, absent by default.
start: dict[Stock, Quantity] = {recruiter: 0 * U, pair: 0 * U}
