"""A local calcium pulse competes with ATP synthesis for electrical drive.

R03 CPX-5966 Description and GO:0036444 (inferred). Count a preassembled
MICU-regulated inner membrane channel pool on the matrix side. No subunit
counts inferred from (0). Assume stable complexes for a short pulse.
https://pmc.ncbi.nlm.nih.gov/articles/PMC9557913/ reports cooperative
45Ca uptake (250 nM to 10 micromolar, WT HEK cells) with Hill slope ~4.
Borrow the gate shape only. The specific variant and local volume are
unresolved. Approximate local calcium with shared exchangeable cytosolic
calcium and neglect outer membrane resistance, efflux and buffering.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixCalciumEntry(Component):
    source = (
        "CPX-5966. Each inward divalent charge consumes two monovalent "
        "drive equivalents in a purely electrical approximation. No proton "
        "transfer by MCU or absolute membrane voltage is inferred. Assume "
        "half gating at 1 U and 0.1 U/T influx at unit stocks. Use synthetic "
        "joint availability ceilings for cardiac binding and ATP synthesis."
    )
    channels: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    half = parameter(1 * U)
    permeability = parameter(0.2 / (U * U * T), nonnegative=True)
    availability = parameter(2 / T, nonnegative=True)
    ions = share(outside, capacity=availability * outside, grant=proportional)
    charge = share(drive, capacity=availability * drive, grant=proportional)
    _fourth = outside * outside * outside * outside
    _gate = _fourth / (_fourth + half * half * half * half)
    uptake = cycle(
        rate=permeability * channels * outside * drive * _gate,
        per_cycle=[spend(1, outside), spend(2, drive), form(1, inside)],
        publish_extent=True,
    )


channels = cell.stock(matrix, "active_mcu_micub", U)
matrix_calcium = cell.stock(matrix, "matrix_calcium", U)
entry = MatrixCalciumEntry(channels=channels, outside=calcium, inside=matrix_calcium, drive=gradient)
parts: tuple[Component, ...] = (entry,)
# Unit capacity and no imported ions in the tracked cohort at pulse start.
start: dict[Stock, Quantity] = {channels: 1 * U, matrix_calcium: 0 * U}
