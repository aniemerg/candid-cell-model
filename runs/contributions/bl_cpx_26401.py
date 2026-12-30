'Human Complex Portal CPX-26401, complex-9606.tsv line 1813. SNARE complex STX17-SNAP47-VAMP8. STX17 P56962 x1, SNAP47 Q5SQN1 x1, VAMP8 Q9BV40 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 25686604, 29790818, 37848589, 23217709, 30655294.'

# VAMP8 can occupy the same STX17 and SNAP47 pair as VAMP7 in l11_stx17. Assume the endosomal
# VAMP8 cohort is accessible at the lysosome and returns there on recycling.
# Competition with VAMP7 and the STX7 route changes the availability of closed carriers,
# lysosome slots and free R-SNAREs. The partner set is a reservation, with fusion only at
# contact.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Both primed and cis hold one copy of each chain. Use l09_phagophore for one carrier, one
# lysosomal slot and one released outer coat equivalent per delivery. Only lysosome reformation
# renews the slot.
# After NSF action assume rapid re-pairing of STX17 with the SNAP partner.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_stx7 import vamp8 as right
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.contributions.l11_stx17 import pair as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-26401, complex-9606.tsv line 1813. SNARE complex STX17-SNAP47-VAMP8. STX17 P56962 x1, SNAP47 Q5SQN1 x1, VAMP8 Q9BV40 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 25686604, 29790818, 37848589, 23217709, 30655294. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    on_rate = parameter(0.35 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    scale = parameter(1.2 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, assembled)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * assembled,
        per_cycle=[spend(1, assembled), form(1, left), form(1, right)], publish_extent=True,
    )


class Reset(Component):
    source = "Borrow l11_stx17 NSF reset at 1/(U² T) with one effective ATP per cis set."
    cis: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    reset = cycle(
        rate=turnover * motor * cis * atp,
        per_cycle=[spend(1, cis), form(1, left), form(1, right),
                   spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


cis = cell.stock(cytosol, "cpx_26401_cis", U)
assembled = cell.stock(cytosol, "cpx_26401_primed", U)
route = Assembly(
    left=left, right=right, assembled=assembled,
).named("cpx_26401_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=assembled).named("cpx_26401_primed_access"),
    ph.AutophagicDelivery(closed=ph.closed, ready=assembled, cis=cis, delivered=ph.delivered,
                          outer=ph.outer, available=ph.lys.ready,
                          spent=ph.lys.spent).named("cpx_26401_fusion"),
    Reset(cis=cis, motor=nsf, atp=atp_c, adp=adp_c, pi=phosphate_c,
          left=left, right=right).named("cpx_26401_reset"),
)
start: dict[Stock, Quantity] = {
    cis: 0 * U,
    assembled: 0 * U,
}
