"""Link METTL8 donor turnover to the existing nucleocytosolic SAM pool.

Q70HW3 rows 501565 (EXP), 501566 (IMP). Human carrier reconstitution
(PMID 14674884) supports exchange, and PMID 26522469 links impaired
transport to mitochondrial methylation. As in l06_nnmt, assume rapid
access to the nuclear pool through the cytosol. Model only net inward
delivery under an external SAM excess. Initial matrix SAM enables the
first turnover. Empty matrix SAM and SAH together would preclude exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_mettl8 as inside, l07_kmt2a as outside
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


active = cell.stock(matrix, "active_slc25a26", U)
exchange = MatrixSAMImport(carrier=active, outside_sam=outside.sam, outside_sah=outside.sah,
                           inside_sam=inside.sam, inside_sah=inside.sah)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced carrier insertion at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative SLC25A1 20 T lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Compare with activity disabled at fixed initial donor amounts. Count
# both charged and uncharged modified Thr tRNA in the methyl balance.
start: dict[Stock, Quantity] = {active: 1 * U}
