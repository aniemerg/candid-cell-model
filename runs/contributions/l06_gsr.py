"""Compare matrix GSR turnover during a GLRX2 disulfide pulse.

Trace repeat GLRX2 repair and competing MECR demand. Per reduction
GSH + 2 GSSG and NADPH + NADP are conserved locally. Count imported
GSH, SQOR-bound sulfur acceptor and cytosolic production separately.
An independent cytosolic GSSG pulse can supply the same import route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_glrx2 as grx, l03_p5cs as mito, l05_txnrd1 as cyt
from runs.contributions.l06_cth import gsh
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutathioneReductase(Component):
    source = (
        "P00390 rows 96712 (EXP), 96725 (matrix TAS), 96726 (cytosol IDA), "
        "RHEA:11740. PMID 9631513 purified human erythrocyte enzyme, "
        "pH 7.4 and 37 C at saturating second substrate, Km 18 µM NADPH "
        "and 72 µM GSSG. Borrow the fourfold ratio in both compartments "
        "at synthetic half scales of 0.1 and 0.4 U. Approximate independent "
        "saturation. Count active FAD-loaded enzyme, H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    recycle = cycle(
        rate=turnover * enzyme * disulfide / (disulfide + 0.4 * U) * donor / (donor + 0.1 * U),
        per_cycle=[spend(1, disulfide), form(2, thiol), move(1, donor, spent)],
        publish_extent=True,
    )


matrix_gsr = cell.stock(matrix, "active_gsr", U)
cyt_gsr = cell.stock(cytosol, "active_gsr", U)
gssg = cell.stock(cytosol, "gssg", U)
matrix_repair = GlutathioneReductase(
    enzyme=matrix_gsr, disulfide=grx.oxidized, thiol=grx.reduced, donor=mito.nadph, spent=mito.nadp,
).named("matrix_gsr")
cyt_repair = GlutathioneReductase(
    enzyme=cyt_gsr, disulfide=gssg, thiol=gsh, donor=cyt.nadph, spent=cyt.nadp,
).named("cytosolic_gsr")
# Independent illustrative expression allotments, no relocation of enzyme
# or transfer of reducing equivalents between compartments.
parts: tuple[Component, ...] = (matrix_repair, cyt_repair, *(
    part for protein in (matrix_gsr, cyt_gsr) for part in (
        synthesis(protein, 0.025 * U / T, source="Effective delivery and cofactor loading."),
        degradation(protein, 0.1 / T, source="Assume the GLRX2 10 T replacement scale."),
    )
))
start: dict[Stock, Quantity] = {matrix_gsr: 0.25 * U, cyt_gsr: 0.25 * U, gssg: 0 * U}
