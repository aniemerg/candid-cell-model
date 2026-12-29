"""PMID 12896982. ACF localization and transportin 2 association in
cultured cells motivate an optional intestinal A1CF import route.
Assume one carrier per cargo. Pool Ran-dependent unloading with return.
At fixed cytosolic A1CF pulse vary TNPO2 and compare edited RNA delivery.
Count loaded in both protein totals and nuclear A1CF also in occupied
and committed APOB. Free A1CF can shuttle back before RNA capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l04_a1cf import a1cf, cap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ACFImport(Component):
    source = (
        "Borrow TNPO1 unit capture and transit rates. Assume slower "
        "5 T free return to favor nuclear residence at unit carrier."
    )
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=capture * carrier * cargo,
                 per_cycle=[move(1, cargo, loaded), spend(1, carrier)])
    enter = cycle(rate=transit * loaded,
                  per_cycle=[move(1, loaded, delivered), form(1, carrier)],
                  publish_extent=True)
    shuttle = flow(source=delivered, target=cargo, rate=exit_rate * delivered)


cargo, tnpo2, loaded = (
    cell.stock(cytosol, name, U) for name in ("free_a1cf", "tnpo2", "tnpo2_a1cf")
)
parts: tuple[Component, ...] = (
    ACFImport(cargo=cargo, carrier=tnpo2, loaded=loaded, delivered=a1cf),
    cap.CapAccess(cap=a1cf).named("a1cf_shuttle_access"),
    cap.CapAccess(cap=tnpo2).named("tnpo2_access"),
    synthesis(tnpo2, 0.02 * U / T, source="Assume balanced supply at one U free."),
    degradation(tnpo2, 0.02 / T, source="Borrow TNPO1 free lifetime."),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, tnpo2: 1 * U, loaded: 0 * U}
