"""Q6PJT7 ZC3H14 (MSUT-2) and Q96ED9 HOOK2. Vary the assembled HOOK2
adaptor at fixed ZC3H14 and compare nuclear ZC3H14, ATP5MC1 precursor
processing, the faulty messages sent to surveillance, and the c8 rotor
subunits that follow (l04_zc3h14, l03_atp5mc1).

PMID 19273536 (Guthrie 2009, Hum Mol Genet 18:1825): in a yeast
two-hybrid screen and in vitro binding assays SUT-2 binds ZYG-12, the
sole C. elegans HOOK protein, and of the three human HOOK proteins the
human SUT-2 orthologue (MSUT-2, ZC3H14) binds only HOOK2. Loss of
ZYG-12 raised SUT-2 protein markedly. Demonstrated for human proteins:
the selective HOOK2 contact. Borrowed from C. elegans, with its
direction only: HOOK2 binding lowers the amount of ZC3H14.

Locations to reconcile: the entry places ZC3H14 in nuclear speckles
and HOOK2 at the centrosome. They are reconciled with a cytoplasmic
ZC3H14 pool that exchanges with the nuclear one, so the contact
happens where HOOK2 is. The exchange itself is assumed, not measured,
and no import receptor is resolved. A HOOK2-held ZC3H14 is in neither
the nuclear pool nor available for ATP5MC1 processing.

The clearance of held ZC3H14 returns the adaptor, which is retained
throughout, so one adaptor can clear many ZC3H14. Free ZC3H14 has no
loss anywhere in the cell, so this route is its only one, and the rate
below is an effective clearance covering whatever the worm result
reflects. The hepatocyte half-lives in the entry (20.1 and 20.6 h) are
not mapped to T and are not used; they would also be a gene-level
match to the whole protein, not to the held form. Optional cohort,
empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_akap14 import RegulatoryTransit
from runs.contributions.l01_hook2 import adaptor
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_zc3h14 import factor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NuclearExchange(RegulatoryTransit):
    source = (
        "Reconciles the two reported locations. Borrow the l01_akap14 "
        "reversible passage, 1 T wait in either direction at equal "
        "effective compartment scales. Neither the transport mode nor "
        "the resting split between nucleus and cytoplasm is resolved, "
        "so equal rates leave the two pools equal when nothing draws "
        "on them."
    )


class AdaptorCapture(SkaPairing):
    source = (
        "PMID 19273536 gives the contact, no affinity. Assumed 1:1 "
        "capture at the l01_ska2 scale, 1/(U T) encounter and 2 T "
        "residence, matching the FHIP and motor encounters the same "
        "adaptor takes part in."
    )


class HeldClearance(Component):
    source = (
        "Borrowed direction from the C. elegans ZYG-12 result of PMID "
        "19273536, no rate anywhere. Assumed 0.05/T, the 20 T free "
        "lifetime this file's neighbors use, applied to the held form "
        "only. The adaptor comes back, so it is not consumed."
    )
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    clearance = parameter(0.05 / T, nonnegative=True)
    clear = cycle(rate=clearance * held,
                  per_cycle=[spend(1, held), form(1, partner)], publish_extent=True)


# Owned here: the cytoplasmic ZC3H14 pool and the HOOK2-held form. The
# nuclear pool keeps its owner, l04_zc3h14; it gained a second consumer
# here, so its one policy was added there. The assembled HOOK2 adaptor
# keeps its owner and its existing policy (adaptor_access of HookLoading
# in l11_fhf, bound to this stock through l01_hook2), under whose
# ceiling this capture competes with motor loading, AKTIP and loss.
mobile = cell.stock(cytosol, "cytoplasmic_zc3h14", U)
held = cell.stock(cytosol, "hook2_zc3h14", U)
parts: tuple[Component, ...] = (
    NuclearExchange(mobile=mobile, inside=factor).named("l01_zc3h14_nuclear_exchange"),
    Access(pool=mobile).named("l01_cytoplasmic_zc3h14_access"),
    AdaptorCapture(first=adaptor, second=mobile, pair=held).named("l01_hook2_captures_zc3h14"),
    HeldClearance(held=held, partner=adaptor).named("l01_hook2_held_zc3h14_clearance"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U}

parts = (*parts, *shared_draws(held))
