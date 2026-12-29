"""R-HSA-8848658. Extend the shared CAPN2:CAPNS1 cut, retaining its
effective calcium gate. Compare intact talin attachment and kindlin
capture with identical cleavage flux capacity and head binding on/off.
Count one beta1 and one head per contact. Free plus bound heads should
track released rods in a closed pulse without initial fragments.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_calpain import head
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReleasedHeadContact(Component):
    source = (
        "PMID 10497155 beta1A/1D tail mimics support direct talin head "
        "binding. PMID 11382782 concerns beta3 after calpain cleavage. "
        "Do not transfer the beta3 affinity change. Assume one exposed "
        "head per beta1 tail, borrowing kindlin association and release "
        "for a short pulse with negligible fragment clearance. Exclude "
        "rod-mediated traction from head-only contacts."
    )
    fragment: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * fragment * receptor,
                 per_cycle=[spend(1, fragment), spend(1, receptor), form(1, occupied)],
                 publish_extent=True)
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, fragment), form(1, receptor)])


bound = cell.stock(cytosol, "beta1_talin1_head", U)
parts: tuple[Component, ...] = (ReleasedHeadContact(fragment=head, receptor=tail, occupied=bound),)
start: dict[Stock, Quantity] = {bound: 0 * U}
