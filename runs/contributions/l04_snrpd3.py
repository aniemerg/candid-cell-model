"""P62318, PMIDs 11574479 and 10025403. Assume one SmB-D3 dimer
completes a separate U7 subcore containing LSM10, LSM11, SmE, SmF,
SmG and U7 RNA. This is a distinct supplied subcore, not the free
nuclear LSM11 or RNA in l12_lsm11. Borrow lumped SMN handoff and
nuclear entry from l06_snrpb. Preserve preloaded U1 and U2 inputs.

Compare zero and 0.1 U supplemental U7 subcore with matched dimer
and H2A precursor for H2A maturation and U1/U2 availability. Count
one dimer per completed ring of any type. Include H2A-bound U7 in
particle totals. No new SmB or D3 is produced.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_snrpb import dimer
from runs.contributions.l12_lsm11 import particle
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HistoneRing(Component):
    source = "Assume equal 1/(U T) capture as U1 and U2 and 3/T joint dimer access."
    dimer: Stock = reads_amount(U)
    subcore: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(dimer, capacity=ceiling * dimer, grant=proportional)
    complete = cycle(rate=capture * subcore * dimer,
                     per_cycle=[spend(1, subcore), spend(1, dimer), form(1, product)],
                     publish_extent=True)


subcore = cell.stock(cytosol, "u7_lsm10_lsm11_efg", U)
parts: tuple[Component, ...] = (HistoneRing(dimer=dimer, subcore=subcore, product=particle),)
start: dict[Stock, Quantity] = {subcore: 0 * U}
