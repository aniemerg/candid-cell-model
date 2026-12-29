"""Q14807. PMID 12727876 and PMC2234231 motivate chromosome
loading of the existing chromosome-available Kid pool. PMID 12606572
supports plus-end movement and limited processivity in human motor
fragments. Use a prometaphase window after envelope breakdown with
permissive local Ran and importins. No force or distance calibration.
Compare lattice available to katanin at different arm site amounts.
Both occupied states hold one site and one phosphorylated motor,
but only the transient bridge removes a lattice equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_kif22 import marked, polymer, atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChromosomeContact(Component):
    source = (
        "Use 1/(U T) capture and 2 T arm residence from unmarked "
        "Kid lattice kinetics. Assume shorter 0.5 T passive lattice "
        "residence and alternative ATP-driven release at 1/T at "
        "unit ATP. Spend one ATP per productive contact, retain "
        "Thr463 phosphorylation and keep Kid on the chromosome."
    )
    motor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(attached, capacity=limit * attached, grant=proportional)
    exits = share(bridge, capacity=limit * bridge, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    escape = parameter(2 / T, nonnegative=True)
    step = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * motor * site,
                 per_cycle=[move(1, motor, attached), spend(1, site)])
    leave = cycle(rate=off * attached, per_cycle=[move(1, attached, motor), form(1, site)])
    engage = cycle(rate=capture * attached * track,
                   per_cycle=[move(1, attached, bridge), spend(1, track)])
    slip = cycle(rate=escape * bridge, per_cycle=[move(1, bridge, attached), form(1, track)])
    advance = cycle(rate=step * bridge * atp,
                    per_cycle=[move(1, bridge, attached), form(1, track),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


site, attached, bridge = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("chromosome_arm_kid_sites", "arm_kif22_pthr463", "arm_kif22_pthr463_spindle")
)
parts: tuple[Component, ...] = (
    ChromosomeContact(motor=marked, site=site, attached=attached, track=polymer,
                      bridge=bridge, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
