"""P63151. At matched PIP3 compare ACLY marking and eIF4B
delivery as PABIR1 occupancy changes. B55 alpha recognizes AKT1,
the associated C subunit hydrolyzes pThr308. Return exactly one
phosphate and retain Ser473 for the existing PDPK1 reaction.
One completed reactivation costs one ATP and preserves total AKT1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_phax import pp2a
from runs.contributions.l05_ins_eif4b import akt, primed
from runs.contributions.l10_nak import phosphate_c


class B55AktReset(Component):
    source = (
        "PMID 18042541 B55 alpha targets PP2A to Akt with preference "
        "for Thr308. Assume only this site removed in the initial pulse "
        "and rapid cytosolic accessibility. Use l09_pabir1 soluble "
        "trimer convention. Borrow PHAX unit-input hazard 1/T at "
        "1 U free enzyme, dilute combined clients and buffered water."
    )
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * trimer * active,
                  per_cycle=[move(1, active, primed), form(1, phosphate)], publish_extent=True)


parts: tuple[Component, ...] = (
    B55AktReset(trimer=pp2a, active=akt, primed=primed, phosphate=phosphate_c),
)
start: dict[Stock, Quantity] = {}
