"""At fixed RAB8A and waiting PKD2 compare channel arrival and influx
after varying Rab19-GTP. Include membrane patches in vesicle counts,
leaving the original dock intact. Include one nucleotide per Rab.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow
from runs.contributions.l01_dzip1l import paired as zone_paired
from runs.contributions.l08_rabin8 import delivery
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cep83 import docked, vesicles
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MembraneGrowth(Component):
    source = (
        "A4D1S5 RHEA:19669. PMC7880532 epithelial ciliogenesis links "
        "Rab19 to cortical clearance, tethering and growth. Assume "
        "permissive HOPS, one GTP-loaded Rab per supplemental carrier "
        "and hydrolysis on incorporation, with buffered water. Use "
        "fixed preloaded Rab over a single transit and a 1 T fusion "
        "at unit reactants. Hypothesize extra receiving membrane "
        "increases RAB8A delivery by up to twofold at 1 U half response, "
        "without assigning direct Rab19 binding to PKD2."
    )
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    added: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    transport: Flow = reads_flow(U / T)
    retained: Stock = reads_amount(U)
    fusion = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(1, nonnegative=True)
    retention_half = parameter(1 * U, within=(0.001, 1000))
    expand = cycle(rate=fusion * active * mobile * docked,
                   per_cycle=[move(1, active, resting), move(1, mobile, added), form(1, phosphate)],
                   publish_extent=True)
    # One replacement for the delivery rate. It carries this file's membrane factor and the
    # transition-zone retention factor of l01_dzip1l, whose half-saturation is restated here.
    # Assume the two act independently, so they multiply.
    capacity = control(target=transport, replace=transport.baseline
                       * (1 + gain * added / (1 * U + added))
                       * (1 + retained / (retention_half + retained)))


active = cell.stock(cytosol, "preciliary_rab19_gtp", U)
resting = cell.stock(cytosol, "preciliary_rab19_gdp", U)
added = cell.stock(cytosol, "added_ciliary_membrane_patches", U)
parts: tuple[Component, ...] = (
    MembraneGrowth(active=active, resting=resting, mobile=vesicles, docked=docked,
                   added=added, phosphate=phosphate_c, transport=delivery.deliver,
                   retained=zone_paired),
)
start: dict[Stock, Quantity] = {active: 0 * U, resting: 0 * U, added: 0 * U}
