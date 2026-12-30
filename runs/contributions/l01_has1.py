"""Count new pericellular hyaluronan disaccharides at the cell boundary.

Supply UDP-glucuronate to engage the elongation cohort. Every complete
repeat draws one shared ER-facing UDP-GlcNAc and one UDP-glucuronate,
releasing two UDP for cytosolic recharge. l02_dolichol owns donor sharing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_glycan import donor, udp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HyaluronanExtension(Component):
    source = (
        "CPX-8481 Description, alternating transfer. Q92839(0) leaves "
        "oligomer size open, count competent membrane synthase equivalents. "
        "PMC3581382 Figs 2-3, human HAS1 in COS-1 cells sensitive to donor "
        "pools (~40 and 5 pmol/10000 cells UDP-GlcNAc and UDP-GlcUA). "
        "Retain dependence on both donors in a low-supply approximation. "
        "Amounts per cell are not kinetic constants. Assume one repeat/T "
        "per enzyme at unit donors. Pool two additions and extrusion with "
        "primer available. Do not resolve chain lengths or aborted repeats."
    )
    enzyme: Stock = reads_amount(U)
    amino_sugar: Stock = reads_amount(U)
    uronate: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    repeats: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=activity * enzyme * amino_sugar * uronate,
        per_cycle=[spend(1, amino_sugar), spend(1, uronate), form(2, udp), form(1, repeats)],
        publish_extent=True,
    )


has1 = cell.stock(cytosol, "surface_active_has1", U)
uronate = cell.stock(cytosol, "udp_glucuronate", U)
# Surface bookkeeping on cytosolic handles as in l11_myosin. Product lies outside.
repeats = cell.stock(cytosol, "pericellular_ha_disaccharides", U)
extension = HyaluronanExtension(enzyme=has1, amino_sugar=donor, uronate=uronate, udp=udp, repeats=repeats)
supply = synthesis(has1, 0.1 * U / T, source="Assume membrane delivery balancing loss at 1 U.")
loss = degradation(has1, 0.1 / T, source="Assume effective 10 T surface lifetime.")
parts: tuple[Component, ...] = (
    extension, supply, loss,
    # HAS1 here, HAS3 in l08_has3 and HAS2 in l08_has2 all draw this
    # uronate pool, and it had no published split. The owner adds one.
    Access(pool=uronate, ceiling=1 / T).named("udp_glucuronate_access"),
    # The extruded product is now spent by many components at once: HARE
    # uptake (l11_stab2), the aggrecan, versican V1 and V2 link-protein
    # aggregates (l02_acan, l02_hapln1_vcan, l05_hapln2, ten repeats each),
    # IMPG2 retention (l02_impg2) and HYAL2 complex assembly
    # (l06b_hyal2_nhe1). It carried no ceiling, so the owner adds the one.
    Access(pool=repeats).named("pericellular_ha_disaccharides_access"),
)
# No glucuronate pulse or newly extruded product initially. Background unresolved.
start: dict[Stock, Quantity] = {has1: 1 * U, uronate: 0 * U, repeats: 0 * U}
