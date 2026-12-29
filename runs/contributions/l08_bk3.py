"""Q9NPA1. Select human beta3b. PMID 11382808 supports rapid
incomplete BK inactivation. Use one reversible block after opening
to represent recruitment and blockade together. Assume full occupancy
by four auxiliary chains, omitting mixed stoichiometries. Exclude
subunit exchange and turnover during the fixed-voltage pulse.

At equal ZDHHC22-dependent alpha supply vary beta3b. Compare K
efflux and Na/K pump uptake. Count four alpha per pore across the
original and auxiliary cohorts, four beta3b only in this cohort.
Blockade leaves all eight chains intact and spends no ions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l03_bk as bk
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AuxiliaryBK(Component):
    source = (
        "At 4 U auxiliary chain match l03_bk alpha recruitment hazard, "
        "assuming cooperative assembly from available chains. Preserve "
        "the same calcium dependence, outward drive and closing rate."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    recruitment = parameter(1 / (16 * U * T), nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    enhancement = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    relaxation = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=recruitment * alpha * beta,
                     per_cycle=[spend(4, alpha), spend(4, beta), form(1, closed)], publish_extent=True)
    activate = flow(source=closed, target=opened,
                    rate=(basal + enhancement * signal / (half + signal)) * closed)
    deactivate = flow(source=opened, target=closed, rate=relaxation * opened)
    efflux = flow(source=inside, target=outside, rate=permeability * opened * inside,
                  publish_total=True)


class BetaThreeBlock(AuxiliaryBK):
    source = (
        "Assume rapid block and unblock at four times the closing rate "
        "for appreciable residual current. No millisecond conversion."
    )
    blocked: Stock = reads_amount(U)
    bind = parameter(4 / T, nonnegative=True)
    release = parameter(4 / T, nonnegative=True)
    block = flow(source=AuxiliaryBK.opened, target=blocked, rate=bind * AuxiliaryBK.opened)
    recover = flow(source=blocked, target=AuxiliaryBK.opened, rate=release * blocked)


beta, closed, opened, blocked = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_kcnmb3b", "bk_beta3b_closed", "bk_beta3b_open", "bk_beta3b_blocked",
    )
)
parts: tuple[Component, ...] = (
    BetaThreeBlock(alpha=bk.chain, beta=beta, closed=closed, opened=opened, blocked=blocked,
                   signal=bk.calcium, inside=bk.potassium_in, outside=bk.potassium_out),
    Access(pool=bk.chain).named("kcnma1_alpha_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
