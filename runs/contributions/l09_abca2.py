"""Q9BZC7 GO:0099038. PMID 24201375 NBD-ceramide back-extraction
in ABCA2-expressing cells supports exofacial enrichment. Test direct
ATP-driven movement as a hypothesis on the lysosomal membrane,
mapping exofacial to luminal. Assume the existing C12 tracer is in
that limiting membrane and accessible to ASAH1 only when facing in.
The fluorescent analogue does not establish native C12 specificity.
Count both leaflets and laurate products across export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_asah1 import c12
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CeramideRedistribution(Component):
    source = (
        "PMID 15883154, half-time below one minute at 37 C in model "
        "membranes. No conversion to T. Assume equal leaflets with "
        "passive 1/T in either direction. Borrow ASAH1 1/T turnover "
        "and 1 U midpoint. Assume 1 U ATP midpoint and one ATP per "
        "net active transfer, buffered water, unknown coupling."
    )
    carrier: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    luminal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    diffuse = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    inward = flow(source=outer, target=luminal, rate=diffuse * outer)
    outward = flow(source=luminal, target=outer, rate=diffuse * luminal)
    pump = cycle(rate=turnover * carrier * outer / (1 * U + outer) * atp / (1 * U + atp),
                 per_cycle=[move(1, outer, luminal), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)


active = cell.stock(lysosome, "active_abca2", U)
outer = cell.stock(lysosome, "cytosol_facing_ceramide_d18_1_c12_0", U)
parts: tuple[Component, ...] = (
    CeramideRedistribution(carrier=active, outer=outer, luminal=c12, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=outer).named("abca2_outer_access"),
    Access(pool=c12).named("lysosomal_c12_access"),
    synthesis(active, 0 * U / T, source="Optional lysosomal ABCA2 pulse."),
    degradation(active, 0.05 / T, source="Borrow ASAH1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, outer: 0 * U}
