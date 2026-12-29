"""Link the LDH cofactor pool to MDH2 and the existing respiratory chain.

Q9H1U9 row 678228 (IDA), human SLC25A51, PMID 32906142. Track intact
oxidized NAD only. PMID 41270176 used localized NAD sensors to connect
sustained uptake to mitochondrial membrane potential. Use respiratory
drive as a permissive proxy for polarization. This does not establish
a proton stoichiometry, so no proton equivalents are charged to transport.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_oxidation import nad as matrix_nad
from runs.contributions.l06_ldh4 import nad as cytosolic_nad
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixNADImport(Component):
    source = (
        "Net inward approximation during energized replenishment. Half "
        "drive at 8 U. Luongo et al. Nature 2020, human SLC25A51 in "
        "yeast mitochondria, apparent Km 200 +/- 60 micromolar. "
        "Map 1 U here to 106 micromolar free cytosolic NAD in HEK293T "
        "(Cambronne et al. Science 2016), giving Km 1.89 U. Assume "
        "1.445/T maximal turnover to retain 0.5 U/T at unit carrier "
        "and NAD with saturating drive. Ignore reverse passage."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    half = parameter(8 * U)
    km = parameter(1.89 * U)
    activity = parameter(1.445 / T, nonnegative=True)
    deliver = flow(source=outside, target=inside,
                   rate=activity * carrier * outside / (km + outside) * drive / (half + drive),
                   publish_total=True)


active = cell.stock(matrix, "active_slc25a51", U)
entry = MatrixNADImport(carrier=active, outside=cytosolic_nad, inside=matrix_nad, drive=gradient)
supply = synthesis(active, 0.05 * U / T, source="Assume steady membrane insertion at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow the 20 T SLC25A3 lifetime.")
parts: tuple[Component, ...] = (entry, supply, loss)
# Compare zero activity at the same malate input. Use MDH2 oxidize minus
# reduce extents for net OAA production. Redox cycling retains total NAD(H).
start: dict[Stock, Quantity] = {active: 1 * U}
