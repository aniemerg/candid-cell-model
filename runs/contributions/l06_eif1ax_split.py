"""Reactome 99 R-HSA-72673: eIF1A promotes 80S dissociation.

Resolve vacant couples only. Approximate dissociation and trapping
of free 40S by EIF1AX as one event, competing with IFRD2 and PELO.
PMID 12493757, mammalian initiation assays, supports eIF1A retained
in the 40S preinitiation complex. No ATPase role assigned. Model
capture as permissive for reuse, with eIF3 buffered as in l06_linear.
Each held particle contains a small subunit only. Its matching 60S
already entered spare, so recruitment must not release another one.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_linear as linear, l06_vacant80s as idle
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SubunitCapture(Component):
    source = (
        "Assume unit encounter competing with PELO and 1 T release "
        "of uncommitted 40S. Match linear MAP1B recruitment at 1 U "
        "partners. EIF1AX returns only after joining or prior escape."
    )
    vacant: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    eif1: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = parameter(1 / (U * U * U * U * T), nonnegative=True)
    split = cycle(rate=capture * vacant * factor,
                  per_cycle=[move(1, vacant, held), spend(1, factor), form(1, large)], publish_extent=True)
    escape = cycle(rate=release * held, per_cycle=[move(1, held, small), form(1, factor)])
    recruit = cycle(rate=load * held * ready * template * accessory * eif1,
                    per_cycle=[move(1, held, scanning), spend(1, ready), spend(1, template),
                               spend(1, accessory), spend(1, eif1)], publish_extent=True)


held = cell.stock(cytosol, "eif1ax_captured_40s", U)
parts: tuple[Component, ...] = (
    SubunitCapture(vacant=idle.vacant, factor=linear.eif1a, held=held,
                   large=linear.spare, small=idle.ss.mature, eif1=linear.eif1,
                   ready=linear.ready, template=linear.cap.licensed,
                   accessory=linear.accessory, scanning=linear.scanning),
    Access(pool=held).named("eif1ax_40s_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
