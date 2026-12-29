"""Resolve reversible calmodulin occupancy of the available NPHP5 pool.

Q15051 PMID 15723066 supports calmodulin binding. doi:10.1172/JCI99232
links reduced binding to increased ciliary recruitment in a CEP290-
limited context. Approximate delayed recruitment by requiring calmodulin
release before l11_nphp5 capture. Distinct binding sites may coexist.
This is an availability hypothesis without direct site competition.

With limited positive CEP290 supply compare BBS2 entry at fixed NPHP5
over different repaired calmodulin pulses. Use one effective occupancy
per NPHP5 at fixed calcium conditions as in MSRA. Count each bound
state once in both protein balances. Do not consume calcium here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_msra import repaired
from runs.contributions.l11_nphp5 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalmodulinContact(Component):
    source = (
        "Borrow CEP290 unit-input capture and 4 T residence. Assume "
        "two uses per T for mobile NPHP5. MYLK2 provides calmodulin "
        "allocation. Hold total NPHP5 constant over the entry pulse."
    )
    adapter: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(adapter, capacity=limit * adapter, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * adapter * cam,
                 per_cycle=[move(1, adapter, bound), spend(1, cam)], publish_extent=True)
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, adapter), form(1, cam)])


bound = cell.stock(cytosol, "mobile_nphp5_calmodulin", U)
parts: tuple[Component, ...] = (CalmodulinContact(adapter=free, cam=repaired, bound=bound),)
start: dict[Stock, Quantity] = {bound: 0 * U}
