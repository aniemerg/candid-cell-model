"""Conditional palmitate-dependent dissipation of mitochondrial drive.

R03 P55851 rows 314076 (ISS) and 314081–83 (IDA). PMID 12418549
reports palmitate-stimulated proton movement and nucleotide inhibition
for human UCP2 reconstituted in liposomes. Transfer only those response
directions. Distinguish net dissipation from net lipid import. Assume a
rapidly equilibrating accessible fraction of the l05_pnpla2 free pool.
Each cycle returns palmitate and costs one drive equivalent. This pulse
does not establish a dominant physiological role over C4 transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FattyAcidLeak(Component):
    source = (
        "PMID 12418549. Assume accessible inhibitory nucleotide tracks "
        "cytosolic ATP across the outer membrane. Half activity at 1 U "
        "ATP, no GTP or voltage resolution. Before inhibition, set 0.08/T "
        "at unit carrier and lipid, matching the l10_respiration drive "
        "debit at unit synthase, matrix ADP and phosphate."
    )
    carrier: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    leak = parameter(0.08 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    dissipate = flow(
        source=drive, target=external("dissipated_gradient"),
        rate=leak * carrier * lipid * drive / (1 + inhibition * nucleotide),
        publish_total=True,
    )


active = cell.stock(matrix, "inner_membrane_ucp2", U)
route = FattyAcidLeak(carrier=active, lipid=palmitate, nucleotide=atp_c, drive=gradient)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="No replenishment in the optional preloaded cohort."),
    degradation(active, 0.1 / T, source="Assume 10 T mean residence during the 4 T pulse."),
)
# Vary UCP2 at matched PNPLA2 substrate and measure ATP synthase extent.
# Include dissipate.total in drive loss. No carrier tracer added by default.
start: dict[Stock, Quantity] = {active: 0 * U}
