"""P11166, RHEA:60376. Human erythrocyte D-glucose zero-trans influx
at 37 C gave Km 6.6 ± 0.61 mM (PMID 3993905). Borrow this substrate
measurement for a GLUT1-positive cell with 1 U = 5 mM on both sides.
Do not transfer the 3-O-methylglucose kinetics of PMID 25982116.
Transport-only borrowing does not impose an erythrocyte identity.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, function, parameter, reads_amount
from runs.contributions.l08_trarg1 import glucose, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


@function(units_of="source")
def downhill(source: Quantity, destination: Quantity) -> Quantity:
    return source - destination if source.value > destination.value else 0 * U


class ConstitutiveGlucose(Component):
    source = (
        "Assume symmetric facilitated diffusion and equal reference "
        "volumes. Use a common occupancy denominator and request only "
        "net downhill transfer so stock allocation cannot reverse flux. "
        "Ignore exchange acceleration and asymmetry. Assume maximal "
        "turnover 1/T per surface transporter equivalent."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    half = parameter(1.32 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * carrier / (half + outside + inside)
    enter = flow(source=outside, target=inside,
                 rate=_scale * downhill.of(outside, inside), publish_total=True)
    leave = flow(source=inside, target=outside,
                 rate=_scale * downhill.of(inside, outside), publish_total=True)


carrier = cell.stock(cytosol, "surface_glut1", U)
route = ConstitutiveGlucose(carrier=carrier, outside=outside, inside=glucose)
supply = synthesis(carrier, 0 * U / T, source="Supply optional surface cohort only.")
loss = degradation(carrier, 0.1 / T, source="Assume 10 T residence as for SGLT1.")
parts: tuple[Component, ...] = (route, supply, loss)
# Compare G6P supply under equal kinase and extracellular glucose pulses.
# Influx minus efflux gives the GLUT1 contribution to intracellular gain.
start: dict[Stock, Quantity] = {carrier: 0 * U}
