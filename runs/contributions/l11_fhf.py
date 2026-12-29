"""A pulse of FHIP1A-HOOK1/3 cargo can divert motors from BICD2.

CPX-2353 gives (0) for all multiplicities. Use one intact adaptor equivalent
without assigning subunit counts. A controlled comparison supplies one U of
cargo with normal or absent adaptor supply and initial stock. The empty
default pulse makes no statement about endogenous cargo. Loading locks
one free dynein and dynactin until delivery. Their respective totals include
the BICD2-bound and FHF-bound pools. Reuse the preassembled motor cohort
in l11_dynactin for this short comparison, with no second motor supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HookLoading(Component):
    source = (
        "R03 CPX-2353, ECO:0005547. https://elifesciences.org/articles/74538 "
        "Fig 2, FHIP1A association with Hook1/3 in human cell lines. Fig 3 "
        "motility experiments concern other variants. Assume FHIP1A links "
        "an unspecified cargo to one dynein and dynactin pair. Pool adaptor "
        "attachment and motor recruitment into a single encounter rate, "
        "estimated at one U/T for unit inputs to resolve a short pulse."
    )
    cargo: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    # Free adaptor also competes with its first-order loss. Allow both
    # requests at unit pulse inputs (1.05/T) under the motor-scale ceiling.
    ceiling = parameter(2 / T, nonnegative=True)
    adaptor_access = share(adaptor, capacity=ceiling * adaptor, grant=proportional)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    load = cycle(
        rate=association * cargo * adaptor * motor * scaffold,
        per_cycle=[spend(1, cargo), spend(1, adaptor), spend(1, motor),
                   spend(1, scaffold), form(1, occupied)],
        publish_extent=True,
    )


class HookDelivery(Component):
    source = (
        "Assume productive release only, returning the intact motor and "
        "adaptor. Borrow the shared BICD2 scenario's one ATP equivalent per "
        "delivery and one-T transit at unit ATP. This is an illustrative "
        "rate for the loaded motor, without a variant-specific speed effect."
    )
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=turnover * occupied * atp,
        per_cycle=[spend(1, occupied), spend(1, atp), form(1, arrived), form(1, adp),
                   form(1, motor), form(1, scaffold), form(1, adaptor)],
    )


adaptor = cell.stock(cytosol, "free_fhip1a_hook_fts", U)
cargo = cell.stock(cytosol, "fhf_waiting_cargo", U)
loaded = cell.stock(cytosol, "fhf_loaded_dynein_dynactin", U)
arrived = cell.stock(cytosol, "fhf_delivered_cargo", U)
loading = HookLoading(
    cargo=cargo, adaptor=adaptor, motor=dynein, scaffold=dynactin, occupied=loaded,
)
delivery = HookDelivery(
    occupied=loaded, adaptor=adaptor, motor=dynein, scaffold=dynactin,
    arrived=arrived, atp=atp_c, adp=adp_c,
)
supply = synthesis(adaptor, 0.05 * U / T, source="Synthetic assembly balances loss at 1 U free.")
loss = degradation(adaptor, 0.05 / T, source="Assume long 20 T free lifetime and bound protection.")
parts: tuple[Component, ...] = (loading, delivery, supply, loss)
start: dict[Stock, Quantity] = {adaptor: 1 * U, cargo: 0 * U, loaded: 0 * U, arrived: 0 * U}
