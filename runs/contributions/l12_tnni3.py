"""Conditional cardiac units with available active PAK3. PMID 12242269
measured a roughly +0.25 pCa50 shift in rat skinned cardiac fibers.
Multiple proteins were phosphorylated. Assign the full shift to one
effective troponin I phosphate as a sensitivity scenario only. Neither
endogenous cardiac PAK3 supply nor force is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import CardiacGate, CardiacMotor, blocked, calcium, heads
from runs.contributions.l01_pak3 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TroponinSensitivity(Component):
    source = (
        "Assume only calcium-free units exchange phosphate. Use 1 T "
        "transfer at unit active PAK3 and ATP and 4 T effective "
        "phosphatase waiting time. Approximate the pCa shift by "
        "reducing release to 10**(-0.25)/T at unchanged association "
        "in the one-site gate. Keep wild-type myosin demand per unit."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(plain, capacity=limit * plain, grant=proportional)
    recovery = share(modified, capacity=limit * modified, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * atp,
                 per_cycle=[move(1, plain, modified), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=loss * modified, per_cycle=[move(1, modified, plain), form(1, pi)])


marked = cell.stock(cytosol, "cardiac_thin_unit_ptnni3", U)
opened = cell.stock(cytosol, "cardiac_thin_unit_ptnni3_ca", U)
parts: tuple[Component, ...] = (
    TroponinSensitivity(kinase=active, plain=blocked, modified=marked,
                        atp=atp_c, adp=adp_c, pi=phosphate_c),
    CardiacGate(calcium=calcium, closed=marked, permissive=opened,
                release=0.56234 / T).named("ptnni3_gate"),
    CardiacMotor(units=opened, heads=heads, atp=atp_c, adp=adp_c).named("ptnni3_motor"),
)
# At equal calcium pulses vary PAK3 and sum both motor ATP demands.
# Count both new states toward thin units and opened toward bound Ca.
start: dict[Stock, Quantity] = {marked: 0 * U, opened: 0 * U}
