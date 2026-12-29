"""Compare DHRS3 turnover within a fixed active RDH10-DHRS3 cohort.

Follow all-trans retinal available to ALDH1A3 and retinol for RBP1.
One round trip consumes NADPH and NAD+, forming NADP+ and NADH with
no net retinoid loss. Compare with DHRS3 catalysis off at equal
assembled complex to isolate reduction from reciprocal activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinoidComplex(Component):
    source = (
        "O75911 reverse RHEA:25033. PMC4031538 HEK293 coexpression "
        "increased retinol production 1.7-fold at 5 micromolar retinal. "
        "PMC5392580 supports opposing activities in a multimeric complex. "
        "Use active assemblies as units without specifying subunit count. "
        "Select NADPH-linked DHRS3 reduction and NAD-linked RDH10 "
        "oxidation at the cytosolic ER face. Match RDH11 assumed 1/T "
        "turnover at unit retinoid and saturating cofactor, with 1 U "
        "cofactor midpoints for both arms. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    dhrs3 = parameter(1 / (U * T), nonnegative=True)
    rdh10 = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(rate=dhrs3 * enzyme * aldehyde * donor / (donor + 1 * U),
                   per_cycle=[move(1, aldehyde, alcohol), move(1, donor, spent)], publish_extent=True)
    oxidize = cycle(rate=rdh10 * enzyme * alcohol * acceptor / (acceptor + 1 * U),
                    per_cycle=[move(1, alcohol, aldehyde), move(1, acceptor, reduced)], publish_extent=True)


active = cell.stock(cytosol, "er_active_rdh10_dhrs3", U)
route = RetinoidComplex(enzyme=active, aldehyde=retinal, alcohol=retinol,
                        donor=nadph, spent=nadp, acceptor=nad, reduced=nadh)
supply = synthesis(active, 0.05 * U / T, source="Effective mature assembly balancing unit abundance.")
loss = degradation(active, 0.05 / T, source="Borrow RDH11 assumed 20 T assembly lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
