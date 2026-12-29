"""P07510 fetal muscle alpha1(2) beta1 delta gamma receptor.

PMC1156846 measured human receptors expressed in oocytes. Borrow
fetal/adult burst durations (7.9/4.1 ms) for inverse effective closing
and conductances (37.9/62.2 pS) for both permeability ratios. These
are comparative weights only. With matched raw chain pulses, gamma
competes with epsilon for alpha, alpha-delta and beta. Compare K loss
during and after an extracellular ACh pulse. Count two ligand molecules
per open receptor across both forms. One gamma enters each new pentamer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l10_nak as pump
from runs.contributions.l01_chrnd import alpha, ad, beta
from runs.contributions.l11_chrne import CationCurrent, ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FetalEndplate(Component):
    source = __doc__
    gamma: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    ag: Stock = reads_amount(U)
    ad: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    # Extend l01_chrnd dimer assembly and 2/T access assumption.
    # Mature receptors stable during pulse. Pool delivery with assembly.
    limit = parameter(2 / T, nonnegative=True)
    dimer_access = share(ad, capacity=limit * ad, grant=proportional)
    beta_access = share(beta, capacity=limit * beta, grant=proportional)
    ligand_access = share(ligand, capacity=limit * ligand, grant=proportional)
    pairing = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(4 / (U * U * T), nonnegative=True)
    closing = parameter((4 * 4.1 / 7.9) / T, nonnegative=True)
    pair = cycle(rate=pairing * alpha * gamma, per_cycle=[spend(1, alpha), move(1, gamma, ag)])
    deliver = cycle(rate=assembly * ag * ad * beta,
                    per_cycle=[spend(1, ad), spend(1, beta), move(1, ag, closed)], publish_extent=True)
    bind = cycle(rate=activation * closed * ligand * ligand,
                 per_cycle=[move(1, closed, opened), spend(2, ligand)])
    close = cycle(rate=closing * opened, per_cycle=[move(1, opened, closed), form(2, ligand)])


gamma, ag, closed, opened = (
    cell.stock(cytosol, name, U)
    for name in ("available_chrng", "chrna1_chrng", "closed_fetal_achr", "open_fetal_achr")
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    FetalEndplate(gamma=gamma, alpha=alpha, ag=ag, ad=ad, beta=beta,
                  ligand=ligand, closed=closed, opened=opened),
    CationCurrent(opened=opened, na_i=pump.sodium_in, na_o=pump.sodium_out,
                  k_i=pump.potassium_in, k_o=pump.potassium_out,
                  permeability=(0.2 * 37.9 / 62.2) / (U * T)).named("fetal_endplate_current"),
    synthesis(gamma, 0 * U / T, source="Conditional fetal muscle gamma supply."),
    degradation(gamma, 0.05 / T, source="Assume 20 T lifetime for unmatched gamma."),
    SharedDraw(pool=gamma).named("cytosol_available_chrng_shared_draw"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gamma, ag, closed, opened)}
