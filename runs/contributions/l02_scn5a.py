"""Optional beta1-associated Nav1.5 assembly and disc recruitment.

Q14524 GO:0086006 (IEA) and 421787-8 (IMP). Rodent cardiac expression
and heterologous assays PMID 11238277 motivate a beta-associated
cohort, not obligatory beta1 or a fixed modulation of gating. Assume
one beta1 per added pore, retained through delivery. Existing reserve
has its own partners. No voltage or physiological time calibration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_nav16 import beta1
from runs.contributions.l12_pkp2 import reserve, surface
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DiscChannelPulse(Component):
    source = (
        "Assembly includes maturation to reserve in 1 T at unit beta1. "
        "Activation removes pores from duty-averaged l12_pkp2 conductance. "
        "Borrow 4/T inactivation and 0.5/(U T) open flux from l12_nav16, "
        "omitting late current and recovery for this single transient. "
        "Only the shared sodium pump charges restoration to ATP."
    )
    pore: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    disc: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    limit = parameter(4 * U / T, nonnegative=True)
    beta_access = share(beta, capacity=limit, grant=proportional)
    disc_access = share(disc, capacity=limit, grant=proportional)
    assembly = parameter(1 / (U * T), nonnegative=True)
    drive = parameter(0 / T, nonnegative=True)
    inactivation = parameter(4 / T, nonnegative=True)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    mature = cycle(rate=assembly * pore * beta,
                   per_cycle=[spend(1, pore), spend(1, beta), form(1, available)], publish_extent=True)
    activate = flow(source=disc, target=opened, rate=drive * disc)
    relax = flow(source=opened, target=inactive, rate=inactivation * opened)
    admit = flow(source=outside, target=inside, rate=permeability * opened * outside, publish_total=True)


pore = cell.stock(cytosol, "er_scn5a", U)
opened = cell.stock(cytosol, "nav15_open", U)
inactive = cell.stock(cytosol, "nav15_inactivated", U)
pulse = DiscChannelPulse(pore=pore, beta=beta1, available=reserve, disc=surface, opened=opened,
                         inactive=inactive, outside=sodium_out, inside=sodium_in)
parts: tuple[Component, ...] = (pulse,)
start: dict[Stock, Quantity] = {pore: 0 * U, opened: 0 * U, inactive: 0 * U}
