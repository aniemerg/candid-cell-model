"""R-HSA-1363276, PP2A dephosphorylates p130. The companion of
R-HSA-1363274, which l06_rbl1_pp2a just gave an enzyme. l10_rbl2_cdk4
phosphorylates p130 on three modeled sites and returns it at a lumped
0.25/T, calling the phosphatase unidentified; the event's reference is
the same B55alpha study. This gives that return the same holoenzyme,
and the lumped rate there is set to zero with this change so the
phosphates are not removed twice.

Enzyme and molecular form: the soluble PP2A B55 holoenzyme of l04_phax,
acting on CDK4-phosphorylated p130. What distinguishes the changed form
downstream: only unphosphorylated p130 forms the quiescent pocket
contact with E2F4:DP1 in l10_rbl2_cdk4, so the restored protein takes
that pair back from Multicilin, GMNC and p107, while the phosphorylated
form waits and is retired. Three phosphates return per p130, as that
module counts them.

p130 return now competes for the holoenzyme with p107 return
(l06_rbl1_pp2a), PHAX recovery (l04_phax), PABIR1 holding (l09_pabir1)
and the IER5 route (l05_b55_ier5), which is the point: one phosphatase
pool decides how fast both pocket proteins come back.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_phax import pp2a
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_rbl2_cdk4 import marked, rbl2


class P130Restore(Component):
    source = (
        "R-HSA-1363276 with PMID 20663872 as its reference, the "
        "B55alpha study. Borrowed unchanged from l06_rbl1_pp2a: the "
        "1/(U T) per-phosphatase reset of l04_phax, the holoenzyme "
        "retained, water and protons buffered. Assumed: three "
        "phosphates per p130, matching the three sites l10_rbl2_cdk4 "
        "puts on, and the same effective rate as for p107, which no "
        "measurement here separates. The other nineteen reported sites "
        "stay outside this accounting, as in that module. Written out "
        "rather than inherited from l06_rbl1_pp2a, because the number "
        "of phosphates differs."
    )
    phosphatase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reset = parameter(1 / (U * T), nonnegative=True)
    recover = cycle(rate=reset * phosphatase * marked,
                    per_cycle=[move(1, marked, restored), form(3, pi)],
                    publish_extent=True)


# No new stock. Phosphorylated and free p130 keep their owner
# (l10_rbl2_cdk4) with its policies, the holoenzyme keeps l04_phax and
# the phosphate pool keeps l10_nak.
parts: tuple[Component, ...] = (
    P130Restore(phosphatase=pp2a, marked=marked, restored=rbl2,
                pi=phosphate_c).named("l06_rbl2_pp2a_restore"),
)
start: dict[Stock, Quantity] = {}
