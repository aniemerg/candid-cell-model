"""O43747. PMID 19841138 connects AP-1 and KIF13A to endosomal
positioning and TYRP1 delivery in melanocytes. PMC3418312 supports
TYRP1 tail recognition by AP-1. Interpret l09_clvs1 adaptor as the
shared AP1G1-containing AP-1A complex, omitting neuronal clavesin in
this scenario. No claim of isolated gamma-chain cargo specificity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l08_bloc3 import melanosome
from runs.contributions.l09_clvs1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeripheralSorting(Component):
    source = (
        "Assume one cargo and one motor unit per occupied AP-1A. "
        "Use 1 T unit encounter, 2 T cargo residence before dispatch "
        "and l12_kif5c track dependence. Pool tubule extension and "
        "unloading, one ATP budget per trip. Release intact motor and "
        "adaptor. Leave pigment chemistry unresolved."
    )
    coat: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    sort = cycle(rate=binding * coat * cargo,
                 per_cycle=[move(1, cargo, selected), spend(1, coat)])
    abort = cycle(rate=release * selected,
                  per_cycle=[move(1, selected, cargo), form(1, coat)])
    load = cycle(rate=binding * selected * motor,
                 per_cycle=[move(1, selected, moving), spend(1, motor)])
    arrive = cycle(rate=transit * moving * atp * lattice / (1 * U + lattice),
                   per_cycle=[move(1, moving, distal), form(1, coat), form(1, motor),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


motor, cargo, selected, moving = (
    cell.stock(cytosol, name, U) for name in (
        "available_kif13a", "endosomal_tyrp1", "ap1a_tyrp1", "kif13a_ap1a_tyrp1",
    )
)
distal = cell.stock(melanosome, "delivered_tyrp1", U)
parts: tuple[Component, ...] = (
    Access(pool=selected).named("ap1a_tyrp1_access"),
    Access(pool=motor).named("kif13a_access"),
    PeripheralSorting(coat=adaptor, motor=motor, cargo=cargo, selected=selected, moving=moving,
                      distal=distal, lattice=polymer, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional melanocyte motor pulse."),
    degradation(motor, 0.01 / T, source="Borrow slow kinesin-1 free turnover."),
)
# Vary KIF13A and follow AP-1A return to VAMP4 sorting at matched cargo.
# Both intermediates count in AP-1A and TYRP1. Moving holds the motor.
start: dict[Stock, Quantity] = {s: 0 * U for s in (motor, cargo, selected, moving, distal)}
