"""Illustrative competition between free ALDH2 removal and assembly."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.destinations import subunit
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class FreeALDH2Loss(Component):
    source = (
        "R03 P05091 row 125350 (GO:0005759, TAS) supports matrix localization. "
        "Assume a sustained synthetic challenge can retire free subunits before "
        "assembly or reassembly. Selectivity and rate are hypothetical. Count "
        "retired subunit equivalents cumulatively without assigning a fate."
    )
    free: Stock = reads_amount(U)
    challenge: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    sensitivity = parameter(0.2 / (U * T), nonnegative=True)
    # Synthetic capacity shared proportionally with tetramer assembly.
    ceiling = parameter(1 / T, nonnegative=True)
    sharing = share(free, capacity=ceiling * free, grant=proportional)
    remove = flow(source=free, target=retired, rate=sensitivity * challenge * free)


challenge = cell.stock(matrix, "aldh2_free_loss_challenge", U)
retired = cell.stock(matrix, "aldh2_retired_free_subunits", U)
loss = FreeALDH2Loss(free=subunit, challenge=challenge, retired=retired)
parts: tuple[Component, ...] = (loss,)
# No imposed challenge or accumulated removals at the start of the cohort.
start: dict[Stock, Quantity] = {challenge: 0 * U, retired: 0 * U}
