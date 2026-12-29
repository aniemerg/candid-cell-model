"""Q9H9J4. PMID 33786993 mammalian cell assays support USP42
binding the ZNRF3 DIR and deubiquitination in an LGR4 ternary
complex. Keep RSPO1 and LGR4 associated until existing dissociation.
The returned complex can be retagged. Free ZNRF3 can rejoin FZD8
or LRP6 sorting. Assume one Ub per RSPO1 package as in R-HSA-4641246.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_rspo1 import marked, captured
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DirBinding(InhibitorBinding):
    source = (
        "Borrow 1/(U T) encounter and 0.5/T release from LGR6 assembly. "
        "Assume one bound USP42 blocks uptake until release or cleavage."
    )


class SurfaceRescue(Component):
    source = "Match 1/T RSPO1 uptake for first-order cleavage, buffered water."
    held: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    rescue = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, complexed), form(1, enzyme), form(1, ub)],
                   publish_extent=True)


active = cell.stock(cytosol, "surface_accessible_usp42", U)
held = cell.stock(cytosol, "usp42_rspo1_lgr4_ub_znrf3", U)
parts: tuple[Component, ...] = (
    DirBinding(inhibitor=active, partner=marked, bound=held),
    SurfaceRescue(held=held, complexed=captured, enzyme=active, ub=ubiquitin).named("usp42_rescue"),
    *(Access(pool=s).named("usp42_" + key + "_access")
      for s, key in ((marked, "marked"), (active, "active"), (held, "held"), (captured, "captured"))),
    synthesis(active, 0 * U / T, source="Optional surface-accessible USP42 pulse."),
    degradation(active, 0.1 / T, source="Borrow free ZNRF3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}
