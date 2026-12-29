"""Follow an added two-site mitochondrial tRNA(Lys) cohort.

Q9Y606 GO:0160153 IMP 785531. Human placental mitochondrial tRNA(Lys)
contains both modifications (NAR 26:1636, 1998). Human target mapping
(doi:10.1038/s41592-024-02439-8, Fig 5h) supports PUS1 dependence of
mitochondrial pseudouridine at 27/28. Pool site identity and count two
isomerizations. No nucleotide or methyl donor is consumed by PUS1.

For a sensitivity comparison add immature material and treat both marks
as a condition for this cohort's entry to KARS1. This deliberately strong
assumption does not apply to the existing Lys tRNA pool. Use the same
1/T unit-enzyme rate for both sites, as in METTL8 at unit donor.
Allow charged Lys tRNA to return from a generic downstream elongation
step on the shared matrix ribosome. The extra acceptor demand is
illustrative. Without that demand the original charging pulse remains.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_aass as lys, l03_ears2 as glu, l03_mettl8 as thr, l03_mrps10 as rib
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysIsomerization(Component):
    source = "Q9Y606. Preserve tRNA count through both isomerizations."
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    first = flow(source=precursor, target=single, rate=activity * enzyme * precursor, publish_total=True)
    second = flow(source=single, target=mature, rate=activity * enzyme * single, publish_total=True)


class LysExtension(glu.GluElongation):
    source = "Reuse matrix elongation kinetics and buffered GTP for an illustrative Lys demand."


active = cell.stock(matrix, "active_pus1", U)
precursor = cell.stock(matrix, "lys_trna_before_pus1", U)
single = cell.stock(matrix, "lys_trna_one_psi", U)
extended = cell.stock(matrix, "lys_extended_peptide", U)
processing = LysIsomerization(enzyme=active, precursor=precursor, single=single, mature=lys.free)
extension = LysExtension(
    ribosomes=rib.small, donor=lys.charged, free=lys.free, acceptor=thr.product, product=extended,
)
parts: tuple[Component, ...] = (
    processing, extension,
    synthesis(active, 0.05 * U / T, source="Assume balanced matrix import of PUS1."),
    degradation(active, 0.05 / T, source="Assumed 20 T mean lifetime as for KARS1."),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, single: 0 * U, extended: 0 * U}
