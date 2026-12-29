"""At matched peripheral pigment and active Rab36 vary MREG.
Compare repeated MLPH capture and RILP remaining for late endosomes.
Docked and moving states hold pigment, MREG and RILP-ORP1L. Only
the moving state occupies dynein and dynactin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_rab36 as pigment
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PigmentDock(Component):
    source = (
        "Q8N565 PMID 22275436 cultured melanocytes MREG-RILP-p150 "
        "and inward transport. Treat the RILP pool with ORP1L as "
        "passenger as in Rab36. Assume exclusive alternative loading "
        "on mature peripheral units, membrane-accessible MREG, "
        "1 T recruitment at unit inputs and 2 T escape before motor "
        "capture. Borrow Rab36 motor and ATP scales. Buffer water."
    )
    pigment: Stock = reads_amount(U)
    mreg: Stock = reads_amount(U)
    rilp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loading = parameter(0.5 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * pigment * mreg * rilp,
                 per_cycle=[move(1, pigment, held), spend(1, mreg), spend(1, rilp)])
    escape = cycle(rate=release * held,
                   per_cycle=[move(1, held, pigment), form(1, mreg), form(1, rilp)])
    load = cycle(rate=loading * held * motor * partner,
                 per_cycle=[move(1, held, moving), spend(1, motor), spend(1, partner)])
    deliver = cycle(rate=travel * moving * atp,
                    per_cycle=[move(1, moving, returned), form(1, mreg), form(1, rilp),
                               form(1, motor), form(1, partner), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


free, held, moving = states = tuple(cell.stock(pigment.melanosome, name, U) for name in (
    "available_mreg", "mreg_rilp_pigment", "mreg_rilp_motor_pigment",
))
parts: tuple[Component, ...] = (
    PigmentDock(pigment=pigment.peripheral, mreg=free, rilp=pigment.scaffold, held=held,
                moving=moving, motor=pigment.dynein, partner=pigment.dynactin, returned=pigment.delivered,
                atp=pigment.atp_c, adp=pigment.adp_c, pi=pigment.phosphate_c),
    Access(pool=pigment.peripheral).named("peripheral_pigment_access"),
    Access(pool=free).named("mreg_access"),
    Access(pool=held).named("mreg_rilp_access"),
    synthesis(free, 0 * U / T, source="Optional membrane-available MREG cohort."),
    degradation(free, 0.05 / T, source="Borrow JIP3 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
