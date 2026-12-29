"""The PPAT tetramer is the pool that empties, and the dimers it
releases are what can bind PRPP and glutamine again.

R-HSA-111289, dissociation of the phosphoribosyl pyrophosphate
amidotransferase tetramer. PMID 4726295 (Holmes 1973, human enzyme)
found two interconvertible molecular forms of human PPAT: a large form
that purine ribonucleotides stabilise and a small form that PRPP
promotes, with activity carried by the small form. PMID 4348202
accompanies it on the same preparation. The catalysis itself is already
in l10_ppat, which reuses PRPP from l12_nampt, glutamine from l05_snat1,
phosphoribosylamine into l05_shmt1 and the shared PPi pool; that
reaction is not reimplemented.

What this adds, and what it replaces. l10_ppat represented the purine
feedback phenomenologically, as a non-depleting factor
midpoint/(midpoint + AMP + GMP) multiplying the rate, citing PMID
13654403 for the feedback and noting the assumption of equal AMP and
GMP contributions with no synergy. That factor was standing in for this
event: the nucleotides do not slow a single enzyme species, they shift
it into the inactive tetramer. The factor is therefore removed from
l10_ppat in the same commit and the equilibrium is written out here, so
the feedback is counted once. Active PPAT in l10_ppat is the small,
catalytically competent form; the tetramer declared here is the large
one.

Stoichiometry and what is and is not consumed. Two active units make one
tetramer and one tetramer releases two, so the inactive pool empties into
active dimers that re-enter the l10_ppat reaction. AMP, GMP and PRPP are
read and not spent: they are allosteric effectors in the cited work, and
l10_ppat already treated them as non-depleting. Spending them here would
invent a consumption Holmes did not measure and would clash with the
purine and salvage pools that own them.

Measured, borrowed, assumed. Measured: that purine ribonucleotides drive
the large form, PRPP the small form, and that activity follows the small
form. Assumed and replaceable: every number. Association at 0.5/(U T)
and basal dissociation at 0.1/T put the resting equilibrium near the
1 U active amount l10_ppat starts from, so removing the old inhibition
factor does not change the unstimulated reference. Half-maximal
nucleotide drive at 1 U summed AMP and GMP keeps the l10_ppat midpoint
scale, and half-maximal PRPP drive at the same 1 U keeps one scale for
both effectors; neither denominator can empty. Equal AMP and GMP
contributions and no synergy are carried over from l10_ppat. The
threefold PRPP acceleration of dissociation is a shape choice: Holmes
reported the direction, not a rate.

What another component sees. Added AMP or GMP now moves PPAT into the
tetramer rather than damping one species, so phosphoribosylamine supply
to GART (l05_shmt1) falls, PRPP is left for NAMPT and the salvage routes
(l12_nampt), and glutamine is spared for its other consumers. Raising
PRPP does the reverse twice over: it drives dissociation and then feeds
the reaction the released dimers run. The tetramer carries its own
first-order loss, so protein parked in it is retired rather than held
out of the balance for ever.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions import l10_ppat as ppat
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class FormEquilibrium(Component):
    source = (
        "PMID 4726295 and PMID 4348202, human PPAT interconverted by "
        "purine ribonucleotides and PRPP. Two active units per tetramer. "
        "Effectors are read, never spent. Assumed 0.5/(U T) association "
        "with saturable nucleotide drive, 0.1/T basal dissociation and a "
        "threefold PRPP acceleration, both saturable at the 1 U scale "
        "l10_ppat already uses. Buffered Mg and no separate monomer, "
        "subunit exchange or nucleotide site count."
    )
    dimer: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    prpp: Stock = reads_amount(U)
    assembly = parameter(0.5 / (U * T), nonnegative=True)
    basal_release = parameter(0.1 / T, nonnegative=True)
    prpp_release = parameter(0.3 / T, nonnegative=True)
    midpoint = parameter(1 * U, nonnegative=True)
    associate = cycle(
        rate=assembly * dimer * dimer * (amp + gmp) / (midpoint + amp + gmp),
        per_cycle=[spend(2, dimer), form(1, tetramer)],
        publish_extent=True,
    )
    dissociate = cycle(
        rate=(basal_release + prpp_release * prpp / (midpoint + prpp)) * tetramer,
        per_cycle=[spend(1, tetramer), form(2, dimer)],
        publish_extent=True,
    )


tetramer = cell.stock(cytosol, "inactive_ppat_tetramer", U)
parts: tuple[Component, ...] = (
    FormEquilibrium(dimer=ppat.active, tetramer=tetramer, amp=amp, gmp=gmp,
                    prpp=prpp).named("l06b_ppat_form_equilibrium"),
    # Dissociation and retirement both draw the tetramer, so it carries one
    # ceiling. The active pool keeps the policy its owner l10_ppat now
    # publishes, and this module adds none to it.
    Access(pool=tetramer).named("l06b_inactive_ppat_tetramer_access"),
    # The tetramer is formed by association, not born, so it takes no
    # supply. It does need a loss of its own: without one, protein moved
    # into the inactive form would leave the retirement l10_ppat owns.
    degradation(tetramer, 0.1 / T,
                source="Borrow the 10 T lifetime l10_ppat assumes for the active form. "
                       "No evidence that the large form is cleared at a different rate."),
)
# The active small form stays with l10_ppat for its declaration, starting
# amount, supply and loss. Compare phosphoribosylamine supply to GART, PRPP
# left for NAMPT and the tetramer fraction across added AMP, added GMP and
# added PRPP, each against the unstimulated reference.
start: dict[Stock, Quantity] = {tetramer: 0 * U}
