"""R-HSA-1363274, PP2A dephosphorylates p107. l10_rbl1_cdk4 has cyclin
D-CDK4 phosphorylate p107 on four sites and returns it at a lumped
0.25/T, saying in its own source that this stands for PP2A B55alpha
with no phosphatase stock debited and citing the same study as this
event. The holoenzyme exists in this cell, so this gives that return
an enzyme, and the lumped rate in that module is set to zero with this
change so the phosphates are not removed twice.

Enzyme and molecular form: the soluble PP2A B55 holoenzyme of l04_phax,
acting on the four-site CDK4-phosphorylated p107. What distinguishes
the changed form downstream: only unphosphorylated p107 binds E2F4:DP1,
so the restored protein re-forms the p107 module of l07_smad_rbl1_myc,
takes E2F4:DP1 back from Multicilin and GMNC, and lets SMAD3:SMAD4
silence the MYC site again; the phosphorylated form instead waits and
is retired. Four phosphates return to the exchangeable pool per p107.

The same holoenzyme is read by PHAX recovery (l04_phax), held by PABIR1
(l09_pabir1) and drawn on by the IER5 route (l05_b55_ier5), so p107
return now competes with those. Methylation state is not resolved here:
l09_lcmt1 and l07_ppme1 keep a separate methyl-sensitive B55 pool.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_phax import pp2a
from runs.contributions.l07_smad_rbl1_myc import rbl1
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_rbl1_cdk4 import marked


class PocketRestore(Component):
    source = (
        "R-HSA-1363274 with PMID 20663872 (Jayadeva 2010, J Biol Chem "
        "285:29863) as its reference, the same study l10_rbl1_cdk4 "
        "names: B55alpha-containing PP2A dephosphorylates p107 in "
        "human cells. No rate is reported there for this substrate. "
        "Borrowed: the 1/(U T) per-phosphatase reset and the release "
        "of four phosphates per substrate from PhaxRecovery in "
        "l04_phax, which happens to carry the same site count. "
        "Assumed: all four CDK4 sites come off in one effective event, "
        "as they went on in one there, the holoenzyme is retained, and "
        "water and protons are buffered. A measured per-site order "
        "would replace this."
    )
    phosphatase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reset = parameter(1 / (U * T), nonnegative=True)
    recover = cycle(rate=reset * phosphatase * marked,
                    per_cycle=[move(1, marked, restored), form(4, pi)],
                    publish_extent=True)


# No new stock. Phosphorylated p107 keeps its owner (l10_rbl1_cdk4) with
# its policy there, free p107 keeps l07_smad_rbl1_myc, the holoenzyme
# keeps l04_phax and the phosphate pool keeps l10_nak.
parts: tuple[Component, ...] = (
    PocketRestore(phosphatase=pp2a, marked=marked, restored=rbl1,
                  pi=phosphate_c).named("l06_rbl1_pp2a_restore"),
)
start: dict[Stock, Quantity] = {}
