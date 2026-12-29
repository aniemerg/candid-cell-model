"""P63151. At matched PIP3 compare ACLY marking and eIF4B
delivery as PABIR1 occupancy changes. B55 alpha recognizes AKT1,
the associated C subunit hydrolyzes pThr308. Return exactly one
phosphate and retain Ser473 for the existing PDPK1 reaction.
One completed reactivation costs one ATP and preserves total AKT1.
Compare residual Thr308 signal and eIF4B delivery across KCTD20
inputs at fixed B55. Do not apply this effect to nuclear B56.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_phax import pp2a
from runs.contributions.l05_ins_eif4b import akt, primed
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class B55AktReset(Component):
    source = (
        "PMID 18042541 B55 alpha targets PP2A to Akt with preference "
        "for Thr308. Assume only this site removed in the initial pulse "
        "and rapid cytosolic accessibility. Use l09_pabir1 soluble "
        "trimer convention. Borrow PHAX unit-input hazard 1/T at "
        "1 U free enzyme, dilute combined clients and buffered water. "
        "Q7Z5Y7 PMID 24156551 reports AKT and PP2A association and "
        "increased pThr308 in cells. Hypothesize reduced access to "
        "B55-mediated reset by analogy with BTBD10. Assume transient "
        "1:1 shielding, no block of substrate phosphorylation, no "
        "direct kinase activity. Approximate protected AKT as A*K/"
        "(Kd+A+K) for low joint occupancy with assumed Kd 1 U. "
        "Hold total cytosolic KCTD20 fixed over the signaling pulse."
    )
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    shield: Stock = reads_amount(U)
    kd = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    _accessible = active * (kd + active) / (kd + active + shield)
    reset = cycle(rate=activity * trimer * _accessible,
                  per_cycle=[move(1, active, primed), form(1, phosphate)], publish_extent=True)


kctd20 = cell.stock(cytosol, "kctd20_available_total", U)
parts: tuple[Component, ...] = (
    B55AktReset(trimer=pp2a, active=akt, primed=primed, phosphate=phosphate_c, shield=kctd20),
)
start: dict[Stock, Quantity] = {kctd20: 0 * U}
