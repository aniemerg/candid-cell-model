"""O15232 and PMID 16287859, mouse cartilage and protein binding
support direct and COMP-mediated retention. Apply to a conditional
human cartilage cohort with sufficient divalent ions. Resolve intact
deposited IX only. At equal MATN3 compare free COMP for type II
pairing and exposed IX for integrin recruitment with either route.
Count one secreted oligomer per occupied form and one COMP pentamer
in carrier and bridge. Both matrix forms retain one NC4-bearing IX.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col9_nc4 import intact
from runs.contributions.l02_comp import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrilinRetention(Component):
    source = (
        "Use one contact per oligomer, exact arm occupancy unresolved. "
        "Assume COMP binds MATN3 before docking and returns on release. "
        "Temporary exclusion from other uses models local crowding. "
        "Borrow l02_comp unit encounter and 1 T residence for each step."
    )
    free: Stock = reads_amount(U)
    comp: Stock = reads_amount(U)
    ix: Stock = reads_amount(U)
    direct: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    indirect = share(carrier, capacity=limit * carrier, grant=proportional)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    attach = cycle(rate=on * free * ix,
                   per_cycle=[move(1, free, direct), spend(1, ix)], publish_extent=True)
    detach = cycle(rate=off * direct, per_cycle=[move(1, direct, free), form(1, ix)])
    bind = cycle(rate=on * free * comp, per_cycle=[move(1, free, carrier), spend(1, comp)])
    split = cycle(rate=off * carrier, per_cycle=[move(1, carrier, free), form(1, comp)])
    retain = cycle(rate=on * carrier * ix,
                   per_cycle=[move(1, carrier, bridge), spend(1, ix)], publish_extent=True)
    release = cycle(rate=off * bridge, per_cycle=[move(1, bridge, carrier), form(1, ix)])


free, direct, carrier, bridge = states = tuple(
    cell.stock(cytosol, "matrix_matn3_" + name, U)
    for name in ("oligomer", "ix", "comp", "comp_ix")
)
parts: tuple[Component, ...] = (
    MatrilinRetention(free=free, comp=active, ix=intact, direct=direct,
                      carrier=carrier, bridge=bridge),
    synthesis(free, 0 * U / T, source="Optional secretion of assembled cartilage MATN3."),
    degradation(free, 0.05 / T, source="Borrow 20 T free extracellular lifetime from COMP."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
