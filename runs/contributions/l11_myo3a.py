"""Optional MYO3A motor pulse. Set unmarked to 1 U in sensory cells.

Compare motor hydrolysis with trans phosphorylation switched off at the
same filament input. Each mark and hydrolysis makes one ADP. Only the
latter releases Pi. Retired motors take their marks out of the boundary.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorFeedback(Component):
    source = (
        "R03 Q8NEV4 GO:0046777, 554433. PMC2975201 Myo3A 2IQ constructs "
        "show trans phosphorylation and reduced actin-activated ATPase. "
        "Borrow kcat ratio (0.51 vs 0.77 per second) and K_ATPase ratio "
        "(19 vs 9 micromolar actin). Normalize unmarked half response to "
        "1 U filament, maximum turnover to 1/T at unit ATP. Assume either "
        "motor state can mark another motor, one effective mark, and "
        "similar marking and hydrolysis rates at all unit inputs. No "
        "basal ATPase or reversal on this pulse."
    )
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    trans = parameter(0.5 / (U * U * T), nonnegative=True)
    motor = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    mark = cycle(rate=trans * (free + marked) * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)],
                 publish_extent=True)
    hydrolysis = cycle(
        rate=motor * atp * actin * (
            free / (actin + 1 * U) + (0.51 / 0.77) * marked / (actin + (19 / 9) * U)
        ),
        per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


unmarked = cell.stock(cytosol, "myo3a_unmarked", U)
marked = cell.stock(cytosol, "myo3a_motor_phosphorylated", U)
feedback = MotorFeedback(free=unmarked, marked=marked, actin=filament,
                         atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(unmarked, 0 * U / T, source="Optional pulse without replacement.")
loss = degradation(unmarked, 0.1 / T, source="Assume 10 T mean lifetime.")
retire = degradation(marked, 0.1 / T, source="Assume same lifetime after marking.")
parts: tuple[Component, ...] = (feedback, supply, loss, retire)
start: dict[Stock, Quantity] = {unmarked: 0 * U, marked: 0 * U}
