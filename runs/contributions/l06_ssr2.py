"""Optional ER-resident supply before SEC61B and SEC61G recruitment.
Vary SSR2 translation and follow Sec61 demand, SRP handoff and return.
Count one SSR2 in each free TRAP set, partner set and completed site.
The established translocon owner retires completed sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_sec61b import alpha
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TrapLoading(Component):
    source = (
        "P43308 PMID 36697828 ER translocon. Count one TRAP beta per "
        "SSR1/3/4 allotment. Assume an assembly-competent Sec61 alpha "
        "and reserve the TRAP-positive route only. Resolve partner "
        "accounting without claiming a physical order. Borrow SEC61G "
        "association 1/(U T). No calcium flux inferred."
    )
    beta: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    trap: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * complement * beta,
                 per_cycle=[move(1, complement, trap), spend(1, beta)])
    reserve = cycle(rate=binding * trap * pore,
                    per_cycle=[move(1, pore, product), spend(1, trap)], publish_extent=True)


message, engaged, beta, partial, trap, pore = (
    cell.stock(cytosol, name, U) for name in (
        "ssr2_mrna", "ssr2_ribosomes", "er_free_ssr2", "er_ssr1_3_4_sets", "er_available_trap",
        "er_sec61alpha_for_trap",
    )
)
# Short stable message pulse. Assume pre-existing membrane insertion
# capacity sufficient for new SSR2. Pool insertion with 1/T completion.
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=beta).named("translate_ssr2"),
    Access(pool=beta).named("ssr2_access"),
    degradation(beta, 0.05 / T, source="Borrow orphan SEC61G lifetime."),
    TrapLoading(beta=beta, complement=partial, trap=trap, pore=pore, product=alpha),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, beta, partial, trap, pore)}
