"""Q92796. Does SAP102 occupancy change access to distal GluN2B?

doi:10.1038/ncb990 reports SAP102:Sec8 interaction and surface
delivery of NMDARs. Apply to one assembled GluN2B-bearing vesicle
unit in the existing KIF17 cohort, before DLG4 retention. Resolve
an optional late tethering route with the shared Sec8-containing
exocyst. Do not add another receptor on delivery. Select one
accessible SAP102 unit per cargo, distinct from the DLG4 pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_apba1 import distal
from runs.contributions.l08_dlg4 import surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DendriticTether(Component):
    source = (
        "Use DLG4 unit encounter and 4 T residence while waiting. "
        "Assume CDK5 site inaccessible after capture and allow 1 T "
        "unit exocyst encounter and 1 T delivery with buffered fusion "
        "partners. No direct kinase or channel modulation inferred."
    )
    scaffold: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    exocyst: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * scaffold * cargo, per_cycle=[move(1, cargo, held), spend(1, scaffold)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, cargo), form(1, scaffold)])
    tether = cycle(rate=recruit * held * exocyst, per_cycle=[move(1, held, docked), spend(1, exocyst)])
    deliver = cycle(rate=release * docked,
                    per_cycle=[move(1, docked, exposed), form(1, scaffold), form(1, exocyst)],
                    publish_extent=True)


scaffold, held, docked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "dendritic_sap102", "sap102_distal_nr2b", "sap102_exocyst_nr2b",
))
parts: tuple[Component, ...] = (
    Access(pool=held).named("sap102_nr2b_access"),
    DendriticTether(scaffold=scaffold, cargo=distal, held=held, exocyst=free,
                    docked=docked, exposed=surface),
)
# Vary SAP102 at matched distal input. Compare DLG4 occupancy
# and CDK5 delay. Both held states retain a receptor and SAP102.
# Only docked retains exocyst. Closed scaffold pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
