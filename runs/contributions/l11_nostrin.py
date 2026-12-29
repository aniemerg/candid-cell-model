"""Conditional endothelial NOS3 withdrawal. Compare NO and ET-1
clearance at matched KLF2 drive with or without recruitable NOSTRIN.
All complexes retain a coupled NOS3 dimer and a CAV1 patch. Neck and
ready retain loaded DNM2, ready alone holds WASL. Count each adaptor
as a trimer. Stop at the internal carrier before recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_snx9 import wasl
from runs.contributions.l07_klf2 import active
from runs.contributions.l11_et1_clearance import coat, loaded, idle, gdp, phosphate_c, Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CaveolarPair(SkaPairing):
    source = (
        "R-HSA-203565 PMIDs 16722822, 16234328. Assume one accessible "
        "CAV1 position per assembled cavin coat in endothelium and one "
        "NOS3 dimer inhibited during residence. Use a preassembled "
        "NOSTRIN trimer as suggested by CHO-eNOS work. Sequential "
        "contacts in event order at assumed 1/(U T) and 0.5/T escape."
    )


class CaveolarEntry(Component):
    source = (
        "PMID 16234328 actin dependence motivates permissive filament "
        "occupancy with assumed 1 U midpoint. Borrow endothelial ET-B "
        "1/T fission with one representative dynamin GTP hydrolysis, "
        "rapid WASL release and persistent carrier-bound NOSTRIN."
    )
    ready: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    bud = cycle(rate=activity * ready * actin / (actin + 1 * U),
                per_cycle=[move(1, ready, internal), form(1, regulator), form(1, motor),
                           form(1, spent), form(1, pi)], publish_extent=True)


trimer, held, linked, neck, ready, internal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "nostrin_trimer", "cav1_nos3", "cav1_nos3_nostrin", "cav1_nos3_nostrin_dnm2",
    "cav1_nos3_nostrin_dnm2_wasl", "internal_cav1_nos3_nostrin",
))
parts: tuple[Component, ...] = (
    synthesis(trimer, 0 * U / T, source="Optional endothelial NOSTRIN trimer pulse."),
    degradation(trimer, 0.05 / T, source="Assume 20 T free lifetime."),
    *(Access(pool=s).named("nostrin_access_" + label) for s, label in (
        (active, "nos3"), (trimer, "trimer"), (held, "patch"),
        (linked, "linked"), (neck, "neck"), (ready, "ready"))),
    *(CaveolarPair(first=a, second=b, pair=c).named("nostrin_bind_" + label)
      for a, b, c, label in ((active, coat, held, "cav1"), (held, trimer, linked, "trimer"),
                             (linked, loaded, neck, "dnm2"), (neck, wasl, ready, "wasl"))),
    CaveolarEntry(ready=ready, actin=filament, internal=internal, regulator=wasl,
                  motor=idle, spent=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
