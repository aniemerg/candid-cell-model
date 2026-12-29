"""CORUM 9965, PMID 20651236. Corneal epithelial association
and localization data support TACSTD2-dependent claudin-7 retention.
In a corneal pulse replace directly supplied junction tails with
lateral CLDN7. Compare ZO-1 actin linkage and ZO-2 recruitment at
fixed claudin input and varying TACSTD2. Include one claudin per
bound pair and per delivered tail across all ZO occupancy states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_tjp1 import sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CornealRetention(Component):
    source = (
        "Assume one TACSTD2 contact protects one lateral CLDN7 from "
        "loss until junction incorporation. Treat positioning as a "
        "handoff releasing TACSTD2 and exposing one PDZ ligand. "
        "Borrow ZO-1 1/(U T) encounter and 0.5/T release, assume "
        "1 T transit and stable junction incorporation over this pulse."
    )
    lateral: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * lateral * escort,
                    per_cycle=[move(1, lateral, protected), spend(1, escort)])
    release = cycle(rate=off * protected,
                    per_cycle=[move(1, protected, lateral), form(1, escort)])
    install = cycle(rate=transit * protected,
                    per_cycle=[move(1, protected, tail), form(1, escort)], publish_extent=True)


lateral, escort, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "lateral_cldn7", "lateral_tacstd2", "tacstd2_cldn7",
))
parts: tuple[Component, ...] = (
    CornealRetention(lateral=lateral, escort=escort, protected=pair, tail=sites),
    Access(pool=lateral).named("cldn7_access"),
    Access(pool=pair).named("tacstd2_cldn7_access"),
    degradation(lateral, 0.1 / T, source="Assume exposed CLDN7 lifetime of ten transit times."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
