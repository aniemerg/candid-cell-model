"""P11166, RHEA:60376. Human erythrocyte D-glucose zero-trans influx
at 37 C gave Km 6.6 ± 0.61 mM (PMID 3993905). Borrow this substrate
measurement for a GLUT1-positive cell with 1 U = 5 mM on both sides.
Do not transfer the 3-O-methylglucose kinetics of PMID 25982116.
Transport-only borrowing does not impose an erythrocyte identity.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, function, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.contributions.l12_lactose import glucose as golgi_glucose
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_adpgk import glucose as lumen
from runs.contributions.l08_trarg1 import glucose, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


@function(units_of="source")
def downhill(source: Quantity, destination: Quantity) -> Quantity:
    # Zero in the caller's own unit: some callers compare ratios or products, not amounts in U.
    return source - destination if source.value > destination.value else source * 0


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
# Human-GEM MAR05027. doi:10.1096/fj.09-146472 used ER glucose
# sensors to study transport during transit. Assume folded GLUT1 can
# transport free glucose until coat capture. G6PC1 and MOGS supply
# the luminal pool and ADPGK competes for it. Hold total nascent GLUT1
# fixed and compare glucose partition as COPII availability varies.
# Both routes conserve glucose. Include all transit states and retired
# surface carriers in the protein balance.
er, loaded, outbound, golgi = (
    cell.stock(cytosol, stage + "_glut1", U) for stage in ("er", "loaded", "outbound", "golgi")
)
# Borrow surface kinetics, including equal accessible volume, in the ER.
transit = ConstitutiveGlucose(carrier=er, outside=lumen, inside=glucose).named("er_glut1_exchange")
# MAR07675. PMID 26886772 supports intracellular targeting in
# mammary epithelium. Assume the arrived GLUT1 cohort is competent
# for transport until surface delivery. Reuse symmetric surface
# kinetics without assigning an extra transporter from liver counts.
# In an alpha-lactalbumin pulse, compare milk.transfer as Golgi
# residence varies. One free glucose leaves the cytosolic pool for
# each net entry and becomes one lactose if Gal transfer follows.
golgi_transit = ConstitutiveGlucose(
    carrier=golgi, outside=golgi_glucose, inside=glucose,
).named("golgi_glut1_exchange")
loss = degradation(carrier, 0.1 / T, source="Assume 10 T residence as for SGLT1.")
parts: tuple[Component, ...] = (
    route, loss, transit, golgi_transit,
    # The surface cohort is drawn by the retirement above and by the
    # cytosolic ATP occupancy of l08b_glut1_atp at the same time, so its
    # one allocation policy belongs here with the declaration.
    Access(pool=carrier).named("surface_glut1_access"),
    Access(pool=golgi_glucose).named("golgi_free_glucose_access"),
    Access(pool=lumen).named("er_free_glucose_access"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("glut1_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=carrier).named("glut1_delivery"),
)
# Compare G6P supply under equal kinase and extracellular glucose pulses.
# Influx minus efflux gives the GLUT1 contribution to intracellular gain.
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, er, loaded, outbound, golgi)}
