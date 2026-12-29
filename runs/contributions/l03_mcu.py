"""Reactome R-HSA-8949178. Human MCU cryo-EM, Cell 2019
S009286741930385X, four MCU with one EMRE per chain. Choose the
MCUb-free 4:4 limit of l03_smdt1. Assembly order is illustrative.
Reuse its final EMRE competition with MCUR1 and m-AAA, MICU
recruitment and the cooperative channel in l03_uniporter.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_smdt1 import bare, free, EMREAssembly
from runs.contributions.l03_uqcrq import membrane_pulse
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PoreAssembly(Component):
    source = (
        "Approximate fast insertion after TOM and stable intermediates "
        "during this pulse. Pair chains then dimers, each depleting at "
        "1/T at 1 U. Neglect current until the regulated pore forms."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    join = cycle(rate=binding * chain * chain,
                 per_cycle=[spend(2, chain), form(1, pair)])
    build = cycle(rate=binding * pair * pair,
                  per_cycle=[spend(2, pair), form(1, pore)], publish_extent=True)


chain, pair, empty, one, two = states = tuple(
    cell.stock(matrix, "mcu_" + label, U)
    for label in ("monomer", "dimer", "empty_tetramer", "one_emre", "two_emre")
)
pulse, initial = membrane_pulse("mcu", chain)
parts: tuple[Component, ...] = (
    *pulse, PoreAssembly(chain=chain, pair=pair, pore=empty),
    # l08_mcub also pairs MCU chains and dimers with MCUB.
    Access(pool=chain).named("mcu_monomer_access"),
    Access(pool=pair).named("mcu_dimer_access"),
    # Borrow effective final-site capture for each earlier addition.
    *(EMREAssembly(free=free, pore=pore, ready=target).named("mcu_emre_" + str(i))
      for i, (pore, target) in enumerate(((empty, one), (one, two), (two, bare)), 1)),
)
# At fixed sensor supply compare matrix Ca and PDP1 activation as
# early pores sequester one, two or three EMRE before completion.
# Count four chains in every pore from empty through active.
start: dict[Stock, Quantity] = {**initial, **{s: 0 * U for s in states}}
