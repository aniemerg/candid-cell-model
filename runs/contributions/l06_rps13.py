"""Compare RPS13 starts with and without nuclear precursor capture.
Trace free, bound and exported messages plus nuclear protein held in
bound RNA. Only mature messages consume shared translation capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Autoregulation(Component):
    source = (
        "P62277, PMID 17380891 human pre-mRNA fragment binding and "
        "in vitro splicing inhibition. Extrapolate to a conditional "
        "intact precursor pulse. Assume one free nuclear RPS13 protects "
        "one precursor from splicing until dissociation. Pool splicing "
        "and export, with spliceosome and import machinery buffered. "
        "Assume 1 U dissociation scale, 1 T residence and 1 T each for "
        "processing and import. Count only excess, unassembled protein."
    )
    transcript: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    cytoplasmic: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=cytoplasmic, target=nuclear, rate=transit * cytoplasmic)
    bind = cycle(rate=capture * transcript * nuclear,
                 per_cycle=[move(1, transcript, retained), spend(1, nuclear)])
    detach = cycle(rate=release * retained,
                   per_cycle=[move(1, retained, transcript), form(1, nuclear)])
    deliver = flow(source=transcript, target=message, rate=maturation * transcript, publish_total=True)


precursor, bound, nuclear = (
    cell.stock(nucleus, name, U) for name in ("rps13_pre_mrna", "rps13_bound_pre_mrna", "free_rps13")
)
message, engaged, protein = (
    cell.stock(cytosol, name, U) for name in ("rps13_mrna", "rps13_ribosomes", "free_rps13")
)
route = Autoregulation(transcript=precursor, retained=bound, message=message,
                       cytoplasmic=protein, nuclear=nuclear)
translate = tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps13")
parts: tuple[Component, ...] = (
    route, translate, Access(pool=nuclear).named("rps13_access"),
    degradation(nuclear, 0.1 / T, source="Borrow RPS15A lifetime for excess protein, no hours mapping."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, bound, nuclear, message, engaged, protein)}
