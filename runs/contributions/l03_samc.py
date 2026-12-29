"""Link METTL8 donor turnover to the existing nucleocytosolic SAM pool.

Q70HW3 rows 501565 (EXP), 501566 (IMP). Human carrier reconstitution
(PMID 14674884) supports exchange, and PMID 26522469 links impaired
transport to mitochondrial methylation. As in l06_nnmt, assume rapid
access to the nuclear pool through the cytosol. Model only net inward
delivery under an external SAM excess. Initial matrix SAM enables the
first turnover. Empty matrix SAM and SAH together would preclude exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l03_mettl8 as inside, l07_kmt2a as outside
from runs.contributions.l03_timm9 import slots, TIMCarrierDelivery, timm22
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixSAMImport(Component):
    source = (
        "GO:0180003. One donated SAM replaces one spent SAH. "
        "Approximate linear response to both partners with a 1 T "
        "initial matrix SAH clearance time at 4 U external SAM and "
        "1 U active carrier. Ignore other counter-substrates."
    )
    carrier: Stock = reads_amount(U)
    outside_sam: Stock = reads_amount(U)
    outside_sah: Stock = reads_amount(U)
    inside_sam: Stock = reads_amount(U)
    inside_sah: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    swap = cycle(
        rate=activity * carrier * outside_sam * inside_sah,
        per_cycle=[spend(1, outside_sam), spend(1, inside_sah),
                   form(1, inside_sam), form(1, outside_sah)],
        publish_extent=True,
    )


class SmallTimAccess(Component):
    source = (
        "R-HSA-1299481. Human TOM-TIM22 supercomplex structure "
        "doi:10.1038/s41594-026-01849-w supports capture by membrane-bound "
        "small Tims. Treat each precursor as TOM-presented on the IMS "
        "face. Infer shared entry for SLC25A26 and SLC25A20 by family. "
        "One effective slot per client. Grant equal unit-input hazards "
        "until their sum reaches 2/T, then partition proportionally."
    )
    free: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(free, capacity=ceiling * free, grant=proportional)


access = SmallTimAccess(free=slots)
precursor = cell.stock(matrix, "ims_slc25a26_precursor", U)
held = cell.stock(matrix, "tim_bound_slc25a26", U)
active = cell.stock(matrix, "active_slc25a26", U)
exchange = MatrixSAMImport(carrier=active, outside_sam=outside.sam, outside_sah=outside.sah,
                           inside_sam=inside.sam, inside_sah=inside.sah)
engaged = cell.stock(matrix, "timm22_slc25a26", U)
delivery = TIMCarrierDelivery(free=slots, client=precursor, held=held, gate=timm22,
                              engaged=engaged, inserted=active).named("samc_delivery")
supply = synthesis(precursor, 0.05 * U / T, source="Keep existing source rate at TOM presentation.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative SLC25A1 20 T lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss, delivery, access)
# Compare with activity disabled at fixed initial donor amounts. Count
# both charged and uncharged modified Thr tRNA in the methyl balance.
# Extra precursor delays SLC25A20 replacement. Include both held states
# in the small Tim balance and begin the added route with no cargo.
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, held: 0 * U, engaged: 0 * U}
