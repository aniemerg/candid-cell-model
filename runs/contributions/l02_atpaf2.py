"""Q8N5M1, PMID 14701807 and NCBI Gene 91647. Protect matrix
ATP5F1A from nonproductive self-association. Model imported chains
separately from the existing assembly-ready pulse. Use a pair as
the smallest trapped oligomer and resolve productive pairing with
ATPAF1-bound beta. Each head still takes three alpha-beta pairs.
Compare trapped alpha and complex V supply at matched beta arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_atp5f1b as head
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class F1AlphaProtection(Component):
    source = (
        "Borrow ATPAF1 1/(U T) capture and handoff. Assume both "
        "factors return on productive pairing, with stalk effects "
        "implicit. Equal unprotected encounter scale with symmetry "
        "factor 1/2. Trap stable over the assembly pulse."
    )
    alpha: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    beta_bound: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    trap = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(rate=association * alpha * factor,
                    per_cycle=[move(1, alpha, protected), spend(1, factor)])
    misassemble = cycle(rate=trap * alpha * alpha,
                        per_cycle=[spend(2, alpha), form(1, trapped)])
    release = cycle(rate=association * protected * beta_bound,
                    per_cycle=[move(1, protected, pair), move(1, beta_bound, carrier), form(1, factor)],
                    publish_extent=True)


alpha, factor, protected, trapped = states = tuple(cell.stock(matrix, name, U) for name in (
    "new_atp5f1a", "free_atpaf2", "atpaf2_alpha", "nonproductive_f1_alpha_pair",
))
parts: tuple[Component, ...] = (
    F1AlphaProtection(alpha=alpha, factor=factor, protected=protected, trapped=trapped,
                      beta_bound=head.bound, carrier=head.chaperone, pair=head.pair),
    Access(pool=alpha).named("new_atp5f1a_access"),
    Access(pool=factor).named("atpaf2_access"),
    Access(pool=head.bound).named("atpaf1_beta_handoff"),
    synthesis(factor, 0.05 * U / T, source="Match illustrative unit ATPAF1 availability."),
    degradation(factor, 0.05 / T, source="Assume 20 T free matrix lifetime."),
)
start: dict[Stock, Quantity] = {alpha: 0 * U, factor: 1 * U, protected: 0 * U, trapped: 0 * U}
