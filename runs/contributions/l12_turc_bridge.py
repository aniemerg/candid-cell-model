"""CPX-26416, PMC7416306 and doi:10.1038/s41467-026-70773-w.
Select human rings retaining one luminal actin and the two MZT1
modules associated with GCP3 and GCP6. Pool MZT2A/B as one input
set of unresolved occupancy. Do not remove GCP chains here. The
GCP4/5/6 and five small complexes already contain their partners.

Replace direct accessory input to l01_tubgcp5. At equal gamma
compare ring production and cytoskeletal incorporation across MZT1
inputs. Count one ACTB per reserved or loaded set and per fourteen
ring-associated gamma units from this route. Ignore late actin exit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_tubgcp5 import accessory
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class AccessoryReservation(Component):
    source = (
        "Reserve components together without proposing an isolated "
        "intermediate. Assume 1/T commitment at unit set equivalents "
        "as for GCP spoke assembly. Leave actin nucleotide implicit."
    )
    actin: Stock = reads_amount(U)
    mzt1: Stock = reads_amount(U)
    mzt2: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    reserve = cycle(rate=capture * actin * (mzt1 / 2) * mzt2,
                    per_cycle=[spend(1, actin), spend(2, mzt1), spend(1, mzt2), form(1, ready)],
                    publish_extent=True)


mzt1 = cell.stock(cytosol, "free_mzt1", U)
mzt2 = cell.stock(cytosol, "mzt2a_b_ring_sets", U)
parts: tuple[Component, ...] = (
    AccessoryReservation(actin=actb_protein, mzt1=mzt1, mzt2=mzt2, ready=accessory).named("turc_bridge_accessoryreservation"),
)
start: dict[Stock, Quantity] = {mzt1: 0 * U, mzt2: 0 * U}
