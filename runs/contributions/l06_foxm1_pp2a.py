"""R-HSA-4088141, PP2A-PPP2R2A dephosphorylates FOXM1. l10_foxm1 drives
FOXM1 from latent to competent with two CDK1 marks and two PLK1 marks
and leaves it there: nothing took those phosphates off, so the
activation was one-way. This adds the reverse with the B55 holoenzyme
this cell already has, the same one that now returns p107
(l06_rbl1_pp2a) and p130 (l06_rbl2_pp2a).

Enzyme and molecular form: the soluble PP2A B55 holoenzyme of l04_phax,
PPP2R2A being the B55alpha subunit the event names, acting on the
fully marked competent FOXM1. What distinguishes the changed form
downstream: only competent FOXM1 occupies the SKP2 promoter in
l04_foxm1 and so raises SKP2 supply and SCF competition (l09_skp2);
latent FOXM1 does neither and has to be primed by CDK1 and PLK1 again,
at four more ATP. Four phosphates return to the exchangeable pool, the
number l10_foxm1 put on.

So the same phosphatase pool now sets how fast FOXM1, p107 and p130 all
return, and PABIR1 holding (l09_pabir1), the IER5 route (l05_b55_ier5)
and PHAX recovery (l04_phax) compete with them for it. The partly
marked intermediates of l10_foxm1 are left alone here, not set to zero:
no evidence places this phosphatase on them.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_foxm1 import factor
from runs.contributions.l04_phax import pp2a
from runs.contributions.l10_foxm1 import latent
from runs.contributions.l10_nak import phosphate_c


class Foxm1Restore(Component):
    source = (
        "R-HSA-4088141 with PMID 21813648 as its reference, as "
        "recalled and not re-read here: PP2A with the B55alpha "
        "subunit dephosphorylates FOXM1 and opposes its activation "
        "during G2/M. No rate is reported for this substrate. "
        "Borrowed: the 1/(U T) per-phosphatase reset used in "
        "l04_phax and in the pocket protein returns. Assumed: all "
        "four marks come off in one effective event, the holoenzyme "
        "is retained, and water and protons are buffered. A measured "
        "per-site order, or a different rate from the pocket "
        "proteins, would replace this."
    )
    phosphatase: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reset = parameter(1 / (U * T), nonnegative=True)
    recover = cycle(rate=reset * phosphatase * competent,
                    per_cycle=[move(1, competent, latent), form(4, pi)],
                    publish_extent=True)


# No new stock. Competent FOXM1 keeps its owner (l04_foxm1), where its
# policy is added with this change; latent FOXM1 keeps l10_foxm1, the
# holoenzyme keeps l04_phax and the phosphate pool keeps l10_nak.
parts: tuple[Component, ...] = (
    Foxm1Restore(phosphatase=pp2a, competent=factor, latent=latent,
                 pi=phosphate_c).named("l06_foxm1_pp2a_restore"),
)
start: dict[Stock, Quantity] = {}
