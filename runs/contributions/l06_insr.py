"""One pass of ligand-bound INSR through activation and uptake.

Use 1 U external insulin and 1 U retained GLUT4 in an adipocyte-like
pulse. Compare faster uptake with the same initial receptor supply.
Count receptors in available, bound, surface-active and internal states.
Both active states retain one representative phosphate. Only the surface
state drives the explicitly tracked mobilization signal. Other signaling
after uptake is unresolved. No inference about glucose control in vivo.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_trarg1 import mobile
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InsulinReceptor(Component):
    source = (
        "CPX-26678 Identifiers and Description, one intact insulin per "
        "preassembled receptor unit. Track a single trans-phosphorylation "
        "event after capture. PMID 8243634, rat liver endosomal receptors "
        "show partial dephosphorylation. Resolve entry only, using DAB2 "
        "pit abundance as a proxy for uptake capacity as in l05_cadm4. "
        "PMC3749349 human adipocytes link insulin to GLUT4 delivery. "
        "Pool downstream signaling into release from retention upstream "
        "of existing tethering. Assume 1/T transitions at unit partners, "
        "rapid capture and stable receptor numbers during the pulse."
    )
    outside: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / (U * T), nonnegative=True)
    signal = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(
        rate=association * receptor * outside,
        per_cycle=[spend(1, receptor), spend(1, outside), form(1, bound)],
        publish_extent=True,
    )
    phosphorylate = cycle(
        rate=activation * bound * atp,
        per_cycle=[spend(1, bound), spend(1, atp), form(1, active), form(1, adp)],
        publish_extent=True,
    )
    uptake = flow(source=active, target=internal, rate=entry * pits * active)
    release = flow(source=retained, target=mobile, rate=signal * active * retained, publish_total=True)


insulin = cell.stock(cytosol, "insulin_outside", U)
receptor = cell.stock(cytosol, "surface_insr", U)
bound = cell.stock(cytosol, "liganded_insr", U)
active = cell.stock(cytosol, "surface_active_insr", U)
internal = cell.stock(cytosol, "internalized_phospho_insr", U)
retained = cell.stock(cytosol, "retained_glut4_vesicles", U)
response = InsulinReceptor(
    outside=insulin, receptor=receptor, bound=bound, active=active, internal=internal,
    pits=pit, atp=atp_c, adp=adp_c, retained=retained, mobile=mobile,
)
parts: tuple[Component, ...] = (response,)
start: dict[Stock, Quantity] = {
    insulin: 0 * U, receptor: 1 * U, bound: 0 * U, active: 0 * U, internal: 0 * U, retained: 0 * U,
}
