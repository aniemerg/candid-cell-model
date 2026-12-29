"""Optional GLUT3-positive surface with a finite D-galactose pulse.

P11169 RHEA:34915, PMID 8457197. Use the apparent galactose Km of
8.5 mM at the GALM scale of 1 mM/U. The 1.4 mM deoxyglucose result
is for a different solute. Reuse the l01_lct external galactose
boundary, with no LCT substrate or active SGLT1 in this comparison.
No assumption of constitutive intestinal GLUT3 expression.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_lct import sugar
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l10_galm import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutThreeEntry(Component):
    source = (
        "Initial inward gradient only, negligible competing glucose. "
        "Assume equal anomer access and rapid equilibration in the bath. "
        "Borrow GALM beta:alpha ratio 2:1 for delivered sugar and the "
        "GLUT1 scale of 1/T per transporter. No ion cotransport."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    half = parameter(8.5 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    _third = activity * carrier * bath / (3 * (half + bath))
    direct = flow(source=bath, target=alpha, rate=_third, publish_total=True)
    rotate = flow(source=bath, target=beta, rate=2 * _third, publish_total=True)


carrier = cell.stock(cytosol, "surface_glut3", U)
route = GlutThreeEntry(carrier=carrier, bath=sugar, alpha=galactose, beta=beta)
supply = synthesis(carrier, 0 * U / T, source="Optional surface pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow GLUT1 illustrative lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# Vary surface GLUT3 at equal bath amounts. Follow galactose-1-P and
# count the sum of both entry totals against external depletion.
start: dict[Stock, Quantity] = {carrier: 0 * U}
