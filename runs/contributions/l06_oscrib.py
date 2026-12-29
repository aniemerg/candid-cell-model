"""At fixed transcript vary upstream start use. Follow lateral SCRIB
and PAR assembly. A translating ribosome makes one product per start.
Count canonical SCRIB across mobile and lateral states separately from
the overlapping product, which cannot substitute for the scaffold.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l06_cp_loop import ChainCompletion
from runs.contributions.l08_scrib import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StartChoice(Component):
    source = (
        "C0HLS1, PMID 34535749. Use mutually exclusive initiation "
        "on the same message. Leaky scanning permits canonical starts. "
        "Assume equal partition as an illustrative midpoint, with shared "
        "translation loading at 1/(U T). No direct trans inhibition by "
        "the overlapping protein. Stable products during the pulse."
    )
    template: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    canonical: Stock = reads_amount(U)
    upstream = parameter(0.5, within=(0, 1))
    loading = parameter(1 / (U * T), nonnegative=True)
    first = flow(source=free, target=alternate, rate=loading * template * free * upstream,
                 publish_total=True)
    bypass = flow(source=free, target=canonical, rate=loading * template * free * (1 - upstream),
                  publish_total=True)


class ScribCompletion(ChainCompletion):
    source = "Borrow the common 1 T completion delay, leaving length dependence unresolved."


message, alternate, canonical, oscrib = (
    cell.stock(cytosol, name, U) for name in
    ("scrib_shared_mrna", "oscrib_ribosomes", "scrib_ribosomes", "new_oscrib")
)
choice = StartChoice(template=message, free=tr.free, alternate=alternate, canonical=canonical)
parts: tuple[Component, ...] = (
    choice,
    ScribCompletion(free=tr.free, engaged=alternate, product=oscrib).named("oscrib_completion"),
    ScribCompletion(free=tr.free, engaged=canonical, product=mobile).named("scrib_completion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, alternate, canonical, oscrib)}
