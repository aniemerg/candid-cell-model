"""PMC5148169 supports basal Gq signaling by human GPR83 in a
heterologous expression system. Restrict the surface pulse to its
constitutively active fraction. Omit disputed peptide input
(PMC10606834). At fixed QRFP receptor input vary accessible GPR83
and compare GNAQ recruitment and PLC drive. Count one receptor,
one GNAQ and one GDP per encounter. Buffer beta-gamma as in QRFP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalCapture(BAF45Binding):
    source = "Assume 1/(U T) capture and 1/T release of resting Gq as in TACR3."


class Gpr83Loading(Component):
    source = "Borrow TACR3 1/(U T) exchange. Recycle receptor immediately on GTP loading."
    occupied: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    load = parameter(1 / (U * T), nonnegative=True)
    exchange = cycle(rate=load * donor * occupied, publish_extent=True,
                     per_cycle=[move(1, occupied, receptor), form(1, alpha),
                                spend(1, donor), form(1, displaced)])


receptor = cell.stock(cytosol, "surface_gpr83_basal", U)
occupied = cell.stock(cytosol, "gpr83_gnaq_gdp", U)
parts: tuple[Component, ...] = (
    BasalCapture(scaffold=receptor, partner=resting, assembled=occupied, release=1 / T).named("gpr83_basalcapture"),
    Gpr83Loading(occupied=occupied, receptor=receptor, alpha=active, donor=gtp, displaced=gdp),
    Access(pool=receptor).named("gpr83_access"),
    Access(pool=occupied).named("gpr83_gnaq_access"),
    synthesis(receptor, 0 * U / T, source="Optional basal-competent surface supply."),
    degradation(receptor, 0.05 / T, source="Assume 20 T free lifetime as for QRFPR."),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, occupied: 0 * U}
