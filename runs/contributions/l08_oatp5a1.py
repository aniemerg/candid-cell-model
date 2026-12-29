"""Human SLCO5A1, Q9H2Y9. PMID 42231149, HEK-OATP5A1 uptake.
Use the L-Tyr apparent Km (169.9 µM), with an assumed bath volume
giving 100 µM per U. Limit to the initial uptake interval with
negligible backflow. Use 102.2 µM for estrone sulfate from the same
study. Assume mutually exclusive occupancy and equal maximal rates.

MAR09880, RHEA:61349. Human ABCC11 transports intact estrone
3-sulfate in LLC-PK1 membrane vesicles (PMC3319924, ref 24).
Conditional coexpression with access to the same exterior. Compare
Tyr entry during a cytosolic conjugate pulse with and without pump.
Sum intact conjugate over both compartments, one ATP per export
per Human-GEM with buffered water.

Compare YARS1 loading and TTL extent with and without surface carrier.
Each Tyr entering the shared free pool leaves the finite bath.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TyrosineUptake(Component):
    source = "Assume one substrate per active carrier per T at saturation."
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ks = parameter(1.022 * U, within=(0.001, 1000))
    km = parameter(1.699 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    capacity = turnover * carrier / (1 + bath / km + external / ks)
    uptake = flow(source=bath, target=free, rate=capacity * (bath / km), publish_total=True)
    recapture = flow(source=external, target=internal, rate=capacity * (external / ks),
                     publish_total=True)


class SulfateExport(Component):
    source = "Assume independent 1 U half-saturation scales and 1/T maximal turnover."
    pump: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    export = cycle(rate=turnover * pump * internal / (half + internal) * atp / (half + atp),
                   per_cycle=[move(1, internal, external), move(1, atp, adp),
                              form(1, pi), form(1, proton)], publish_extent=True)


pump = cell.stock(cytosol, "surface_abcc11", U)
external = cell.stock(cytosol, "external_estrone_3_sulfate", U)
internal = cell.stock(cytosol, "estrone_3_sulfate", U)
carrier = cell.stock(cytosol, "surface_oatp5a1", U)
outside = cell.stock(cytosol, "external_l_tyrosine", U)
route = TyrosineUptake(carrier=carrier, bath=outside, free=l_tyr, external=external, internal=internal)
parts: tuple[Component, ...] = (
    route,
    SulfateExport(pump=pump, external=external, internal=internal, atp=atp_c, adp=adp_c,
                  pi=phosphate_c, proton=h_in),
    synthesis(pump, 0 * U / T, source="Assume no delivery during optional surface pulse."),
    degradation(pump, 0.1 / T, source="Assume 10 T surface lifetime."),
    synthesis(carrier, 0.1 * U / T, source="Assume delivery balances removal at 1 U."),
    degradation(carrier, 0.1 / T, source="Assume 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 1 * U, outside: 1 * U, pump: 0 * U,
                                external: 0 * U, internal: 0 * U}
