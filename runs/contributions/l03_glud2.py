"""P49448 RHEA:15133. Conditional neural GLUD2 expression.
PMID 22658952 reports purified recombinant human GDH2 basal
activity 3–8% of maximal. Select 5% for a sensitivity case.
Compare equal active-site supply by replacing part of GLUD1.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l10_glud1 as g
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuralGlutamateOxidation(g.MatrixGlutamateOxidation):
    source = (
        "Count sites on mature GLUD2 hexamers. Choose matched GLUD1 "
        "and GLUD2 maximal coefficients 0.5/(U² T) and ADP midpoint "
        "1 U for comparison. Basal 0.025 times 20 gives 0.5. "
        "Hold leucine and GTP fixed and extrapolate basal fraction "
        "to NAD-dependent forward reaction. Buffer water and protons."
    )


active = cell.stock(matrix, "active_glud2_sites", U)
route = NeuralGlutamateOxidation(
    enzyme=active, amino=g.glutamate, keto=g.alpha_ketoglutarate, nitrogen=g.ammonium,
    oxidized=g.nad, reduced=g.nadh, adp=g.adp_m, basal=0.025 / (U * U * T), gain=19,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional unit pulse without replacement."),
    degradation(active, 0.05 / T, source="Borrow GLUD1 mean lifetime of 20 T."),
)
# Compare initial EARS2 access at equal glutamate input and low ADP.
# Each oxidation makes one ammonium and one NADH available to complex I.
start: dict[Stock, Quantity] = {active: 0 * U}
