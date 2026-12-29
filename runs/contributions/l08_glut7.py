"""Q6PXP3. Human intestinal GLUT7 expressed in oocytes (PMID
15033637) gives glucose Km 0.3 mM and fructose inhibition IC50 0.060
mM. PMID 29548810 supports uptake of both sugars. Convert glucose
using GLUT1's reference 5 mM/U. Use the fructose inhibition scale
at GLUT5's 1 mM/U only as a provisional competition weight, with
unknown transport Km. Treat both intracellular affinities as symmetric.

An apical sucrase pulse in l10_si supplies both substrates. Glucose
trapping and KHK phosphorylation draw the two internal pools down
separately. Count inward and outward passage of each sugar.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l11_glut5 import fructose, outside as external_fructose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalHexoses(Component):
    source = (
        "Assume equal effective volumes across the membrane, exclusive "
        "occupancy, saturation at 1/T per carrier as for GLUT5 and equal "
        "turnover per occupied site in illustrative amount units."
    )
    carrier: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    fo: Stock = reads_amount(U)
    fi: Stock = reads_amount(U)
    kg = parameter(0.06 * U, within=(0.001, 1000))
    kf = parameter(0.06 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    _rate = maximum * carrier / (1 + (go + gi) / kg + (fo + fi) / kf)
    glucose_in = flow(source=go, target=gi, rate=_rate * go / kg, publish_total=True)
    glucose_out = flow(source=gi, target=go, rate=_rate * gi / kg, publish_total=True)
    fructose_in = flow(source=fo, target=fi, rate=_rate * fo / kf, publish_total=True)
    fructose_out = flow(source=fi, target=fo, rate=_rate * fi / kf, publish_total=True)


carrier = cell.stock(cytosol, "apical_glut7", U)
route = ApicalHexoses(carrier=carrier, go=outside, gi=glucose, fo=external_fructose, fi=fructose)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="No new insertion in the intestinal surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow SGLT1 10 T surface residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
