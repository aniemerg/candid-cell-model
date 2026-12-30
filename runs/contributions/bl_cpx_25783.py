'Human Complex Portal CPX-25783, complex-9606.tsv line 1770. SNARE complex STX17-SNAP29-VAMP7. SNAP29 O95721 x1, VAMP7 P51809 x1, STX17 P56962 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 25686604, 29790818, 37848589, 23217709, 30655294.'

# STX17 recruits a free autophagosomal SNAP29 cohort before VAMP7 engagement. This is a
# paralogy-based alternative to the unresolved SNAP29 and VAMP8 units in l09_phagophore. Keep
# centriolar SNAP29 sets separate.
# STX17 and VAMP7 are also used for the SNAP47 alternative. A reserved set must contact a
# closed carrier and a lysosome slot before fusion.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Both primed and cis hold one copy of each chain. Use l09_phagophore for one carrier, one
# lysosomal slot and one released outer coat equivalent per delivery. Only lysosome reformation
# renews the slot.
# After NSF action return all three partners separately.
# Free SNAP29 starts at 0.25 U. Its assumed 0.02/T loss gives a free mean lifetime of 50 T.
# Supply combines synthesis, maturation and delivery at 0.03 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vamp7 import licensed as third
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.contributions.l11_stx17 import stx as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-25783, complex-9606.tsv line 1770. SNARE complex STX17-SNAP29-VAMP7. SNAP29 O95721 x1, VAMP7 P51809 x1, STX17 P56962 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 25686604, 29790818, 37848589, 23217709, 30655294. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.15 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.04 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    scale = parameter(1 * U, within=(0.05, 5))
    completion = parameter(0.12 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third / (1 + (pair + third) / scale),
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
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
    third: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    reset = cycle(
        rate=turnover * motor * cis * atp,
        per_cycle=[spend(1, cis), form(1, left), form(1, right), form(1, third),
                   spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


right = cell.stock(cytosol, "free_snap29", U)
cis = cell.stock(cytosol, "cpx_25783_cis", U)
pair = cell.stock(cytosol, "cpx_25783_stx17_snap29", U)
assembled = cell.stock(cytosol, "cpx_25783_primed", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_25783_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_25783_pair_access"),
    Access(pool=assembled).named("cpx_25783_primed_access"),
    ph.AutophagicDelivery(closed=ph.closed, ready=assembled, cis=cis, delivered=ph.delivered,
                          outer=ph.outer, available=ph.lys.ready,
                          spent=ph.lys.spent).named("cpx_25783_fusion"),
    Reset(cis=cis, motor=nsf, atp=atp_c, adp=adp_c, pi=phosphate_c,
          left=left, right=right, third=third).named("cpx_25783_reset"),
    Access(pool=right).named("cpx_25783_free_chain_access"),
    synthesis(right, 0.03 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.02 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.25 * U,
    cis: 0 * U,
    pair: 0 * U,
    assembled: 0 * U,
}
