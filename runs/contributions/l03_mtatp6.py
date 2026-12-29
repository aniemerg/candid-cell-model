"""P00846. PMC5866602 human ATP synthase assembly. Use one
ATP6 and one ATP8 per nuclear-encoded acceptor complex, then
stabilization by 6.8PL. Credit active monomers. Only assembled
complex V translocates protons via l10_respiration, preserving
its eight drive units per three ATP rather than adding a leak.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_fastkd5 import upstream
from runs.contributions.l03_mrps10 import material, small
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l10_respiration import active_v
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MembraneDomainCompletion(Component):
    source = (
        "Assume rapid end maturation after FASTKD5 and equal access "
        "to overlapping reading frames on the retained bicistron. "
        "Divide the TRMT61B template 0.5/T scale equally. One "
        "material unit per chain with buffered translation energy "
        "and rapid insertion. Assume unit-input 1 T assembly steps."
    )
    message: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    seal: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    synthesis = parameter(0.25 / (U * U * U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    stabilization = parameter(1 / (U * T), nonnegative=True)
    _rate = synthesis * message * ssu * lsu * supply
    make_six = cycle(rate=_rate, per_cycle=[spend(1, supply), form(1, six)], publish_extent=True)
    make_eight = cycle(rate=_rate, per_cycle=[spend(1, supply), form(1, eight)], publish_extent=True)
    dock = cycle(
        rate=binding * core * six * eight,
        per_cycle=[spend(1, core), spend(1, six), spend(1, eight), form(1, partial)],
    )
    finish = cycle(
        rate=stabilization * partial * seal,
        per_cycle=[spend(1, partial), spend(1, seal), form(1, mature)], publish_extent=True,
    )


six, eight, core, partial, seal = (
    cell.stock(matrix, name, U) for name in (
        "new_mt_atp6", "new_mt_atp8", "atp_synthase_acceptor", "unsealed_atp_synthase", "free_atp5mj",
    )
)
route = MembraneDomainCompletion(message=upstream, ssu=small, lsu=mature_large, supply=material,
                                 six=six, eight=eight, core=core, partial=partial, seal=seal,
                                 mature=active_v)
# Closed precursor pulse. Vary FASTKD5 at fixed junction and drive.
# Each new active monomer retains two chains from shared translation.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {six: 0 * U, eight: 0 * U, core: 1 * U, partial: 0 * U, seal: 1 * U}
