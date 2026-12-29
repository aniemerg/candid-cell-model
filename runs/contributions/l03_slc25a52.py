"""Q3SY17 RHEA:65408. PMID 32906142 supports intact NAD+ uptake by
the human paralogue. Compare an SLC25A52 message pulse with the same
SLC25A51 background. Sum both transport totals for NAD redistribution
between LDH and matrix oxidation. Neither carrier generates new NAD.

Borrow the energized forward law, 8 U drive midpoint and 0.5/(U T)
coefficient of SLC25A51 pending isoform kinetics. No assumed cotransport.
Translation includes rapid membrane delivery. Leave expression conditional.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l03_slc25a51 as baseline, translation as tr
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


active = cell.stock(matrix, "active_slc25a52", U)
message = cell.stock(cytosol, "slc25a52_message", U)
engaged = cell.stock(cytosol, "slc25a52_engaged", U)
entry = baseline.MatrixNADImport(
    carrier=active, outside=baseline.cytosolic_nad, inside=baseline.matrix_nad,
    drive=baseline.gradient,
).named("slc25a52_import")
delivery = tr.Translation(message=message, free=tr.free, engaged=engaged,
                          product=active).named("translate_slc25a52")
parts: tuple[Component, ...] = (
    delivery, entry, degradation(active, 0.05 / T, source="Borrow 20 T SLC25A51 lifetime."),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, active: 0 * U}
