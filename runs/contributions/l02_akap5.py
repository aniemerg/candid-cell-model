"""Optional repaired calmodulin cohort at anchored calcineurin beta.

CPX-998 roster (inferred), one AKAP5, PPP3CB, PPP3R1, calmodulin
and eight calcium ions. Assume the stable preassembled anchored enzyme
already carries four regulatory-subunit ions and catalytic metals. Draw
four exchangeable ions per repaired calmodulin, using a lumped loading
step controlled by first encounter. Only this cohort is followed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_msra import repaired
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalcineurinRelease(Component):
    source = (
        "Hippocampal neurons, doi:10.1038/nsmb.2238. Stronger anchoring "
        "can impair NFAT activation. Allow NFAT access after disengagement "
        "only. Reset combines calcium loss and rapid redocking. Track one "
        "phosphate per reporter site, not full NFAT activation. All rates "
        "assumed for comparable 1 T stages at unit inputs."
    )
    ca: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=association * ca * cam * resting,
                     per_cycle=[spend(4, ca), spend(1, cam), spend(1, resting), form(1, anchored)])
    release = cycle(rate=departure * anchored, per_cycle=[spend(1, anchored), form(1, mobile)])
    reset = cycle(rate=recovery * mobile,
                  per_cycle=[spend(1, mobile), form(4, ca), form(1, cam), form(1, resting)])
    strip = cycle(rate=activity * mobile * substrate,
                  per_cycle=[spend(1, substrate), form(1, product), form(1, pi)], publish_extent=True)


resting, anchored, mobile, substrate, product = (
    cell.stock(cytosol, "akap5_" + name, U)
    for name in ("calcineurin_beta", "cam_anchored", "cam_released", "nfat_p", "nfat_dephos")
)
route = CalcineurinRelease(ca=calcium, cam=repaired, resting=resting, anchored=anchored,
                           mobile=mobile, substrate=substrate, product=product, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# A quarter unit can capture one calcium unit. No turnover of this brief reporter cohort.
start: dict[Stock, Quantity] = {
    resting: 0.25 * U, anchored: 0 * U, mobile: 0 * U, substrate: 1 * U, product: 0 * U,
}
