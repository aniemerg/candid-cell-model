"""RPA12 supply competes for cytosolic ribosomes. Incorporate into
a nuclear RPA1 and five RPABC cohort, before RPA43 recruitment.
Track RPA12 in every subsequent Pol I intermediate, free and engaged
polymerase and retirement. No separate soluble cleavage activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l05_polr1f import partial
from runs.contributions.l07_polr1b import PolICompletion
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Rpa12Arrival(Component):
    source = (
        "Q9P1U0 PMID 34671025 human Pol I. Assume already metallated "
        "subunit, nuclear delivery 1/T as for RPS5 and permissive import "
        "factors. Restrict stable template input to this assembly pulse."
    )
    incoming: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=incoming, target=nuclear, rate=transit * incoming)


class Rpa12Assembly(PolICompletion):
    source = (
        "PMID 34887565. Count one RPA12 per complete complex. "
        "Borrow 2/(U T) RPA43 capture. Assembly order illustrative."
    )


message, engaged, incoming = (
    cell.stock(cytosol, name, U) for name in ("polr1h_mrna", "polr1h_ribosomes", "new_rpa12")
)
nuclear = cell.stock(nucleus, "unassembled_polr1h", U)
early = cell.stock(nucleus, "rpa1_with_five_rpabc", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=incoming).named("translate_polr1h"),
    Rpa12Arrival(incoming=incoming, nuclear=nuclear),
    Rpa12Assembly(subunit=nuclear, partial=early, complete=partial),
    Access(pool=nuclear).named("polr1h_access"),
    degradation(nuclear, 0.1 / T, source="Match unassembled RPA43 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, incoming, nuclear, early)}
