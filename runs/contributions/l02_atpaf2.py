"""Q8N5M1, PMID 14701807 and NCBI Gene 91647. Protect matrix
ATP5F1A from nonproductive self-association. Model imported chains
separately from the existing assembly-ready pulse. Use a pair as
the smallest trapped oligomer and resolve productive pairing with
ATPAF1-bound beta. Each head still takes three alpha-beta pairs.
Compare trapped alpha and complex V supply at matched beta arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import shared_draws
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


class ChaperoneSupport(Component):
    source = (
        "Measured, PMID 28719601 (Li et al. 2017, CLIC): a functional "
        "connection between C7orf55/FMC1 and the mitochondrial ATP synthase "
        "complex, predicted from co-expression and then experimentally "
        "validated. Borrowed from the yeast ortholog, PMID 11410595: FMC1 is "
        "required for assembly and stability of mitochondrial F1-ATPase under "
        "heat stress, in the same step as the ATP12/ATPAF2 chaperone, which "
        "is why the two are taken here as one working unit - free ATPAF2 "
        "protects alpha only once FMC1 has joined it. Borrowed: the 1/(U T) "
        "association and the 1/T parting of the ATPAF1 pairing above. "
        "Assumed: one FMC1 per ATPAF2, and that the support survives a "
        "protection cycle, so the factor released by release above returns "
        "supported. FMC1 is retained, not consumed. No stress condition is "
        "represented, so this stands for the ordinary-temperature "
        "requirement. Implemented, not executed."
    )
    helper: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    supported: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(1 / T, nonnegative=True)
    join = cycle(rate=association * helper * chaperone,
                 per_cycle=[move(1, chaperone, supported), spend(1, helper)], publish_extent=True)
    separate = cycle(rate=parting * supported,
                     per_cycle=[move(1, supported, chaperone), form(1, helper)])


alpha, factor, protected, trapped, helper, supported = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "new_atp5f1a", "free_atpaf2", "atpaf2_alpha", "nonproductive_f1_alpha_pair",
        "free_fmc1", "atpaf2_fmc1",
    )
)
parts: tuple[Component, ...] = (
    # The chaperone that protects alpha is now the supported ATPAF2:FMC1
    # unit, so free ATPAF2 alone no longer suffices.
    F1AlphaProtection(alpha=alpha, factor=supported, protected=protected, trapped=trapped,
                      beta_bound=head.bound, carrier=head.chaperone, pair=head.pair),
    ChaperoneSupport(helper=helper, chaperone=factor, supported=supported),
    Access(pool=alpha).named("new_atp5f1a_access"),
    Access(pool=factor).named("atpaf2_access"),
    Access(pool=head.bound).named("atpaf1_beta_handoff"),
    synthesis(factor, 0.05 * U / T, source="Match illustrative unit ATPAF1 availability."),
    degradation(factor, 0.05 / T, source="Assume 20 T free matrix lifetime."),
)
# FMC1 starts at the same unit scale as the chaperone it supports, so the
# earlier illustrative pulse still has a protected route once the two pair.
start: dict[Stock, Quantity] = {
    alpha: 0 * U, factor: 1 * U, protected: 0 * U, trapped: 0 * U,
    helper: 1 * U, supported: 0 * U,
}


# ATPAF2 (UniProt Q8N5M1, GO:0044183) supplies the matrix pool read by ChaperoneSupport.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ATPAF2", factor, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

parts = (*parts, *shared_draws(supported))
