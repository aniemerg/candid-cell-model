"""Q14003 RHEA:29463. PMID 26997484, Kv3.3/HAX1 recruitment
of Arp2/3 and attenuation of rapid N-type inactivation by cortical
actin. Supply HAX1-competent open tetramers at the start of an
imposed depolarization. Assume one effective occupied HAX1 unit per
channel. Ignore voltage evolution and reopening.

Compare K returned to the pump and competing WASH nucleation at
fixed open cohort with and without available Arp2/3. Count occupied
channels in both Arp2/3 and channel totals. Count local polymer with
all other ACTB forms. Both open forms pass K until inactivation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_arp import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class CorticalGate(Component):
    source = (
        "Borrow SPIN90 encounter and ACTB addition scales. Assume a "
        "preexisting mother filament, implicit nucleotide handling and "
        "local ACTB loss over 4 T. Assume fivefold slower inactivation "
        "at 1 U local actin. Release Arp2/3 on closure. Borrow TRESK "
        "open K permeability at fixed outward drive."
    )
    opened: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    arp: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    capture = parameter(0.7 / (U * T), nonnegative=True)
    extension = parameter(0.5 / (U * T), nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _hazard = closure / (1 + local / (0.25 * U))
    recruit = cycle(rate=capture * opened * arp,
                    per_cycle=[move(1, opened, occupied), spend(1, arp)])
    grow = flow(source=monomer, target=local, rate=extension * occupied * monomer, publish_total=True)
    recycle = flow(source=local, target=monomer, rate=removal * local)
    close = flow(source=opened, target=inactive, rate=_hazard * opened)
    disengage = cycle(rate=_hazard * occupied,
                      per_cycle=[move(1, occupied, inactive), form(1, arp)])
    exit_k = flow(source=ki, target=ko, rate=permeability * (opened + occupied) * ki,
                  publish_total=True)


opened, occupied, inactive, local = (
    cell.stock(cytosol, "kv33_hax1_" + state, U)
    for state in ("open", "open_arp23", "inactive", "local_f_actin")
)
route = CorticalGate(opened=opened, occupied=occupied, inactive=inactive, arp=free,
                     monomer=actb_protein, local=local, ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (route, Access(pool=opened).named("kv33_open_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (opened, occupied, inactive, local)}
