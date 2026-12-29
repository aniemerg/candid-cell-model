"""GTSE1 parks MCAK at a plus end instead of shortening it.

Q9NYZ3 (UniProtKB 2026_04) GTSE1: cytoplasm, cytoskeleton; GO:0008017
enables microtubule binding (IBA); GO:0005881 located_in cytoplasmic
microtubule (IDA, PMID:10974554); function lead "overexpression delays
G2/M phase progression". The entry's binding line is an ancestral
inference, so the molecular form is taken from the primary record instead:
Bendre et al., J Cell Biol 2016; 215(5):631-647, doi:10.1083/jcb.201606081
reports that GTSE1 is an EB1-dependent plus-end tracking protein that
binds the microtubule depolymerase MCAK (KIF2C) and inhibits its
depolymerase activity, tuning microtubule stability for chromosome
alignment; GTSE1 reaches growing ends through SxIP motifs that read EB1.

Which site is limiting, and what responds. The cell already spends two
finite pools at growing ends: the EB1 cohort and the unmodified mitotic
KIF2C motor cohort, both declared with their access policies in
l01_kif18b. That module loads KIF2C onto an EB1-KIF18B tip complex and
shortens the lattice, and l01_mtus2 adds a second, spatially distinct
TIP150 tip complex that does the same with the same substrate access. This
adds a third reader of the same ports whose loaded state does not shorten
anything: one EB1 dimer and one GTSE1 make a tip complex, and that complex
holds one KIF2C. A motor parked there is withheld from both shortening
routes, so lattice removal falls and the soluble dimer pool they feed grows
more slowly, and releasing GTSE1 hands the motor back. That is the
inhibition the 2016 record reports, expressed through the pools the cell
already has rather than as a rate multiplier on someone else's cycle.

Context. The effect is conditional on the mitotic cohort being supplied,
which is the default-off state of l01_kif18b, and on EB1 being present,
since the SxIP route needs it; with no GTSE1 supply the default run is
unchanged. The aurora-marked KIF2C of l01_kif2c and
l01b_kif2c_mark_reset is a separate state and is not touched here, so
nothing is claimed about whether GTSE1 prefers the marked or the unmarked
motor.

Units and provenance. Measured: the EB1 dependence, the MCAK contact and
the inhibition of depolymerase activity (Bendre 2016); the cytoplasmic
microtubule location (PMID:10974554). Borrowed: the 1/(U T) encounter and
2 T residence of l01_ska2, which l01_mtus2 and l02_tjp1_nhs also borrow for
a scaffold contact, used unchanged for both steps so the split follows the
amounts rather than an invented affinity; the 20 T free lifetime used for
the other optional mitotic cohorts. Assumed: one GTSE1 per EB1 dimer and
one KIF2C per tip complex, the limiting case, since no stoichiometry is
reported; and the effective supply and loss below, since GTSE1 has no
transcript in this cell and its G2/M-restricted expression is not modeled,
which the zero default supply records rather than hides.

Illustrative comparison, not a prediction. With the astral cohort of
l01_kif18b supplied, raise GTSE1 from zero and compare the KIF18B and
TIP150 loaded states, the parked motors here, and the cumulative lattice
removal those routes publish. Implemented and parse-checked only; not
imported, compiled or exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l01_kif18b as astral
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TipReading(SkaPairing):
    source = (
        "Bendre 2016 gives the EB1 dependence and the SxIP route, no rate. "
        "Keep the 1/(U T) encounter and 2 T residence that l01_mtus2 "
        "borrows for the other nonmotor tip scaffold, so the two scaffolds "
        "compete on amount alone. One EB1 dimer and one GTSE1 per complex, "
        "both returned on release."
    )


class MotorParking(SkaPairing):
    source = (
        "Bendre 2016 reports that GTSE1 binds MCAK and inhibits its "
        "depolymerase activity. Model that as a dead-end hold: the parked "
        "motor is the same unmodified KIF2C cohort the shortening routes "
        "draw on, it is returned whole on release, and no shortening cycle "
        "and no ATP debit is attached to this state, which is what "
        "inhibition means here. Same borrowed encounter and residence as "
        "the tip step, assumed equal for want of a measured pair."
    )


free, tip, parked = (cell.stock(cytosol, label, U) for label in (
    "available_gtse1", "eb1_gtse1", "eb1_gtse1_kif2c",
))
# Owned here: the free GTSE1 cohort and the two complexes. The tip complex
# needs a policy because the parking step and its own release both spend
# it, and the free cohort because the tip step and the loss both do. EB1
# and the KIF2C cohort keep the policies l01_kif18b declares for them and
# get no second policy, supply or loss here.
parts: tuple[Component, ...] = (
    TipReading(first=astral.eb1, second=free, pair=tip).named("l12_gtse1_eb1_tip"),
    MotorParking(first=tip, second=astral.partner, pair=parked).named("l12_gtse1_parks_kif2c"),
    Access(pool=free).named("l12_available_gtse1_access"),
    Access(pool=tip).named("l12_gtse1_tip_access"),
    synthesis(free, 0 * U / T, source="Optional G2/M GTSE1 supply, raised by the comparison."),
    degradation(free, 0.05 / T, source="Borrowed 20 T free lifetime of the other tip scaffolds."),
)
# Count one EB1 dimer across free, tip and parked; one GTSE1 across free,
# tip and parked; one KIF2C across the motor cohort and parked.
start: dict[Stock, Quantity] = {free: 0 * U, tip: 0 * U, parked: 0 * U}
