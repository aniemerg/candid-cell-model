"""Single depolarized window for the KChIP1-associated Kv4.3 cohort.

Q9UK17 rows 749663-64 support transient outward activity. The human
Kv4.3 N-terminal co-crystal with KChIP1 (doi:10.1038/nn1822) supports
4:4 accounting. Model only that cohort, without inferring that isolated
pores cannot conduct. Resolve neither voltage nor channel current in pA.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransientOutward(Component):
    source = (
        "Use pair encounter as a lumped assembly law with 4:4 consumption. "
        "Assume fixed subunit totals over one wave and rapid trafficking. "
        "Opening follows arrival, then inactivation without repolarization. "
        "Assume an outward electrochemical drive and no reversal in this window."
    )
    pore: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    # With 1 U of each subunit initial consumption is 1 U/T. At the
    # illustrative 4/T opening setting, activation precedes 2/T closure.
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    depolarization = parameter(0 / T, nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * pore * auxiliary,
                     per_cycle=[spend(4, pore), spend(4, auxiliary), form(1, resting)])
    open_gate = flow(source=resting, target=conducting, rate=depolarization * resting)
    inactivate = flow(source=conducting, target=inactive, rate=closure * conducting)
    efflux = flow(source=inside, target=outside, rate=permeability * conducting * inside,
                  publish_total=True)


pore, auxiliary, resting, conducting, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "free_kcnd3", "free_kcnip1", "resting_kv43", "open_kv43", "inactive_kv43",
    )
)
window = TransientOutward(pore=pore, auxiliary=auxiliary, resting=resting, conducting=conducting,
                           inactive=inactive, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (window,)
# Add free partners before opening. Count each assembled state four
# times for each subunit. Shared Na/K ATPase imports two K per turnover.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pore, auxiliary, resting, conducting, inactive)}
