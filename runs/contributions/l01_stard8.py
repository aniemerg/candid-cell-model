"""Compare ROCK2-dependent ezrin marking and Dia1 growth at fixed GEF.

The TSHR and DLC3 branches compete for one lateral SCRIB allocation.
Count the active complex toward both proteins and retain it through
RhoA hydrolysis. GDP-RhoA returns to prenylated membrane inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arhgap18 import signal, membrane
from runs.contributions.l08_scrib import lateral
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DlcDock(SkaPairing):
    source = (
        "PMID 27505894 junctional DLC3:Scribble recruitment. Treat one "
        "PDZ contact as limiting and only free lateral SCRIB as available "
        "for other clients. Assume 1/(U T) binding and 0.5/T escape."
    )


class JunctionalReset(Component):
    source = (
        "Q92502 PMID 17976533 and 27505894. Restrict to junction-accessible "
        "RhoA, approximated by the shared mobile membrane signal. Borrow "
        "ARHGAP18 1/(U T) dilute turnover. Water buffered."
    )
    active: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * active * on,
                  per_cycle=[move(1, on, off), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "available_stard8", U)
active = cell.stock(cytosol, "lateral_scrib_dlc3", U)
parts: tuple[Component, ...] = (
    DlcDock(first=free, second=lateral, pair=active),
    JunctionalReset(active=active, on=signal, off=membrane, pi=phosphate_c),
    Access(pool=free).named("dlc3_access"),
    synthesis(free, 0 * U / T, source="Optional epithelial DLC3 cohort."),
    degradation(free, 0.05 / T, source="Assume free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
