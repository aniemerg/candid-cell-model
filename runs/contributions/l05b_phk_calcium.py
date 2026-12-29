"""R-HSA-453337. The catalyst of the PYGB b-to-a conversion is the
phosphorylase kinase holoenzyme, and this cell holds it already active;
this supplies that active form from a calcium-dependent step.

The conversion itself is here: l08_phkg1_pygb marks the brain
phosphorylase dimer with two ATP using the active PHKG1 holoenzyme sites
that l01_phkg1_tau owns, and l10_phkg1 does the muscle equivalent for
PYGM. Nothing is duplicated. What the event's catalyst group points at,
PHKA1 with PHKB, PHKG1 and calmodulin, is the form question: l01_phkg1_tau
says in its own words to assume preloaded calcium, so the holoenzyme is
simply there in the active state. This module gives that state a source
and makes it conditional on the signal that actually produces it.

Which form, and why calcium is not consumed. The holoenzyme's delta
subunit is calmodulin, bound whether or not calcium is present, so
calcium binding switches an assembled complex rather than recruiting a
partner; it is read here and never spent, following the same convention
l12_itpkb states for its own calcium term. One assembled site becomes one
active site, so the cohort is conserved across the switch.

Which free partner becomes limiting, and who sees it. The assembled but
calcium-free sites declared here, a closed cohort over the pulse as in
l01_phkg1_tau. Every site that switches is a site this pool no longer
has, and the active pool it feeds is contested on the other side: the
brain phosphorylase marking in l08_phkg1_pygb, the muscle route through
l10_phkg1 and the soluble tau phosphorylation in l01_phkg1_tau all read
it, so more calcium means more of all three at once. Exchangeable
calcium (l01_cardiac) is the shared input, the same pool the dense-core
fusion and the other calcium-gated steps here read.

What the switch changes downstream. Glycogen. Active holoenzyme marks
the phosphorylase b dimer, and the a form breaks glycogen down to
glucose 1-phosphate for PGM1 even at low AMP, which is the contrast
l08_phkg1_pygb and l10_pygb draw. So a calcium rise reaches glycogenolysis
through this step, which is the physiological point of having the kinase
under calcium control at all.

Assumed. The rate and the midpoint. No figure for the calcium activation
of the human holoenzyme in these units was found, so the switch runs at
the house 1/(U T) with a 1 U calcium midpoint, the same scale
l12_itpkb and the other calcium-gated steps here use, and the
denominator cannot vanish. One-way as written: deactivation when calcium
falls is not modeled, and the active pool's own loss in l01_phkg1_tau is
what removes it. The PKA-dependent activation of the alpha and beta
subunits, the other half of this enzyme's control, is a separate event
and is not built here. Replaceable.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_phkg1_tau import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalciumSwitch(Component):
    source = (
        "R-HSA-453337 names the phosphorylase kinase holoenzyme, PHKA1 "
        "with PHKB, PHKG1 and calmodulin, as the catalyst of the b-to-a "
        "conversion; PMID 2667896, its reference, and the enzyme's "
        "subunit composition support an integral calmodulin subunit that "
        "makes activity calcium-dependent. Assumed: 1/(U T) switching at "
        "unit assembled sites with a 1 U calcium midpoint, the house "
        "scale for calcium terms here, and one active site per assembled "
        "site. Calcium is read and never consumed, as in l12_itpkb. "
        "One-way: no deactivation step."
    )
    resting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    switching = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    activate = cycle(
        rate=switching * resting * signal / (half + signal),
        per_cycle=[move(1, resting, ready)],
        publish_extent=True,
    )


# Declared and owned here: only the assembled, calcium-free cohort, as a
# closed pulse with no supply or loss of its own, matching the closed
# cohort l01_phkg1_tau keeps. The active holoenzyme sites keep their
# owner (l01_phkg1_tau, with the one supply and one loss for them) and
# this module only adds to that pool; exchangeable calcium keeps
# l01_cardiac and is only read. Nothing draws on the pool declared here
# besides this switch, so it needs no policy.
resting = cell.stock(cytosol, "phkg1_assembled_holoenzyme_sites", U)
parts: tuple[Component, ...] = (
    CalciumSwitch(resting=resting, ready=active, signal=calcium,
                  ).named("l05b_phk_calcium_switch"),
)
# Supply assembled sites and compare calcium loaded or empty at matched
# phosphorylase b: with calcium the active pool fills and the b-to-a
# marking in l08_phkg1_pygb proceeds, so glucose 1-phosphate reaches PGM1
# without an AMP rise; with none the assembled sites sit unused.
start: dict[Stock, Quantity] = {resting: 0 * U}
