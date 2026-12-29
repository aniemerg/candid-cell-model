"""Compare productive RPL10A starts and UPF3B demand with matched
precursors. Each processing event sends one transcript to exactly one
route. Protein returns on unproductive processing. A candidate does
not guarantee decay and cannot make full-length RPL10A here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l06_rps13 import Autoregulation
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_upf3b import message as candidate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class AlternativeSplicing(Autoregulation):
    source = (
        "P62906. Nucleic Acids Res 44 (2016) 5585, human RPL10A "
        "splicing reporter in mouse cells supports excess L10a favoring "
        "unproductive splicing. Assume conserved occupancy dependence in "
        "this human cohort with one nuclear protein per bound precursor. "
        "Borrow RPS13 binding, pooled import and productive export rates. "
        "Assume unproductive processing competes equally with protein "
        "release and delivers a surveillance candidate to l10_upf3b."
    )
    surveillance: Stock = reads_amount(U)
    alternate = parameter(1 / T, nonnegative=True)
    divert = cycle(rate=alternate * Autoregulation.retained,
                   per_cycle=[move(1, Autoregulation.retained, surveillance),
                              form(1, Autoregulation.nuclear)], publish_extent=True)


precursor, bound, nuclear = (
    cell.stock(nucleus, name, U) for name in ("rpl10a_pre_mrna", "rpl10a_bound_pre_mrna", "free_rpl10a")
)
message, engaged, protein = (
    cell.stock(cytosol, name, U) for name in ("rpl10a_mrna", "rpl10a_ribosomes", "free_rpl10a")
)
route = AlternativeSplicing(transcript=precursor, retained=bound, message=message, surveillance=candidate,
                            cytoplasmic=protein, nuclear=nuclear)
translate = tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl10a")
parts: tuple[Component, ...] = (
    route, translate, Access(pool=nuclear).named("rpl10a_access"),
    degradation(nuclear, 0.1 / T, source="Borrow RPS13 free lifetime, no hours mapping."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, bound, nuclear, message, engaged, protein)}
