"""RHEA:11260 and RHEA:11264. Compare PRDX1 demand and RTCB protection across
free ligase inputs at fixed total nuclear PYROXD1. The free enzyme
competes with the existing ligase capture step. Keep the bound
acceptor pathway unchanged. Total enzyme includes free oxidized,
free reduced and RTCB-bound. One NADPH or NADH per reduction and
one oxygen per peroxide formed on this branch.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_sod1 import oxygen, cytosolic
from runs.contributions.l06_ldh4 import nadh, nad
from runs.contributions.l12_pyroxd1 import enzyme, nadph, nadp
from runs.nuclear_inventory import cell, nucleus


class FreeFlavin(Component):
    source = (
        "PMIDs 33930333 and 40069351, purified human PYROXD1. Use "
        "NADPH for nuclear flavin reduction. Lump release of NAD(P)+ "
        "into hydride transfer. Follow slower molecular oxygen turnover "
        "of the unprotected fraction only. Assume 1 T reduction and "
        "4 T reoxidation at unit partners. Buffer protons and assume "
        "rapid pore exchange as for nuclear SOD1. No peroxide yield "
        "assigned to RTCB-bound enzyme."
    )
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    regenerated: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduction = parameter(1 / (U * T), nonnegative=True)
    # PMID 40069351, comparable in vitro NADH and NADPH kinetics.
    # Use equal low-substrate coefficients with nucleocytoplasmic
    # exchange implicit. Compare lactate turnover as NADPH varies.
    alternate_rate = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(0.25 / (U * T), nonnegative=True)
    charge = cycle(rate=reduction * oxidized * donor,
                   per_cycle=[move(1, oxidized, reduced), move(1, donor, spent)])
    alternate = cycle(rate=alternate_rate * oxidized * alternative, publish_extent=True,
                      per_cycle=[move(1, oxidized, reduced), move(1, alternative, regenerated)])
    release = cycle(rate=oxidation * reduced * gas, publish_extent=True,
                    per_cycle=[move(1, reduced, oxidized), move(1, gas, product)])


flavin = cell.stock(nucleus, "free_reduced_pyroxd1", U)
parts: tuple[Component, ...] = (
    FreeFlavin(oxidized=enzyme, reduced=flavin, donor=nadph, spent=nadp,
               alternative=nadh, regenerated=nad, gas=oxygen, product=cytosolic),
)
start: dict[Stock, Quantity] = {flavin: 0 * U}
